#pragma once
#include "common.hpp"
#ifdef __AVX2__
#include <immintrin.h>
#endif

// Costs for comparing an entire read to alternative placements are roughly
// twice negative log likelihoods, relative to matching the read perfectly.
struct Query {
    const string *fwd=nullptr;
    string rev;
    vector<Byte> weight[2];
    int n=0;
    const char* data(bool rc) {
        if (!rc) return fwd->data();
        if (rev.empty()) revcomp(*fwd,rev);
        return rev.data();
    }
    void load(const Read& r) {
        fwd=&r.seq;
        n=r.seq.size();
        rev.clear();
        weight[0].resize(n);
        weight[1].resize(n);
        static const auto penalty=[] {
            array<Byte,256> costs{};
            for (int i=0;i<256;i++) {
                int q=i-33;
                costs[i]=q>=35?9:q>=30?8:q>=26?7:q>=23?6:q>=20?5:q>=17?4:q>=14?3:q>=11?2:1;
            }
            return costs;
        }();
        for (int i=0;i<n;i++)
            weight[0][i]=weight[1][n-i-1]=penalty[Byte(r.qual[i])];
    }
};

struct Runs {
    struct Op { int len; char code; };
    vector<Op> ops;
    void push(int n,char c) {
        if (n<=0) return;
        if (!ops.empty() && ops.back().code==c) ops.back().len+=n;
        else ops.push_back({n,c});
    }
    void appendReverse(const Runs& x) {
        for (auto i=x.ops.rbegin();i!=x.ops.rend();++i) push(i->len,i->code);
    }
    string str(bool reverse=false) const {
        string s;
        for (size_t i=0;i<ops.size();++i) {
            Op a=ops[reverse?ops.size()-i-1:i];
            appendNum(s,a.len); s+=a.code;
        }
        return s;
    }
};

constexpr int unreachable=1000000;
struct Site {
    I64 start;
    int id;
    bool rev;
    int support, extent;
    int score=-1;
    int shift=0, length=0;
    string path{};
    double rank() const { return support+extent*0.06; }
    bool close(const Site& o,int radius) const {
        return rev==o.rev && id==o.id && abs(start+shift-o.start-o.shift)<=radius;
    }
};

// Align a whole oriented query semi-globally. d is reference - query - base
// after consuming i query bases. Insertion and deletion retain separate states.
struct ShortAlign {
    vector<Byte> trace;
    Runs back;
    static constexpr int width=32, half=width/2;
    static constexpr int openI=12, openD=14, extI=3, extD=1;
#ifdef __AVX2__
    // Each byte holds 255 - cost for one diagonal. Saturation to zero
    // discards paths that cannot beat any representable complete path.
    struct alignas(32) Row { Byte h[32], ins[32]; };
    vector<Row> rows;
    bool vectorBand(Query& query,const Reference& ref,Site& c) {
        int n=query.n;
        const char *q=query.data(c.rev);
        const Byte *w=query.weight[c.rev].data();
        auto& chr=ref.ctg[c.id];
        I64 base=c.start-half;
        if (base<chr.lo || base+n+31>chr.hi) return false;
        const char *r=ref.seq.data()+base;
        using V=__m256i;
        auto splat=[](int x){return _mm256_set1_epi8(x);};
        V zero=_mm256_setzero_si256(),h=splat(-1),ins=zero;
        V ramp=_mm256_setr_epi8(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
                                  1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16);
        rows.resize(n+1);
        memset(rows[0].h,255,32);
        memset(rows[0].ins,0,32);
        for (int i=0;i<n;i++) {
            V equal=_mm256_cmpeq_epi8(splat(q[i]),_mm256_loadu_si256((const V*)(r+i)));
            V m=_mm256_subs_epu8(h,_mm256_andnot_si256(equal,splat(w[i])));
            V opened=_mm256_subs_epu8(h,splat(openI));
            V v=_mm256_subs_epu8(_mm256_max_epu8(opened,ins),splat(extI));
            ins=_mm256_alignr_epi8(_mm256_permute2x128_si256(v,zero,0x21),v,1);
            V a=_mm256_max_epu8(m,ins);
            // A deletion of length L loses openD + L. Propagate the
            // best origin through each half by a parallel prefix maximum.
            V p=_mm256_max_epu8(a,_mm256_subs_epu8(_mm256_slli_si256(a,1),splat(1)));
            p=_mm256_max_epu8(p,_mm256_subs_epu8(_mm256_slli_si256(p,2),splat(2)));
            p=_mm256_max_epu8(p,_mm256_subs_epu8(_mm256_slli_si256(p,4),splat(4)));
            p=_mm256_max_epu8(p,_mm256_subs_epu8(_mm256_slli_si256(p,8),splat(8)));
            V carry=_mm256_shuffle_epi8(_mm256_permute2x128_si256(p,p,0x00),splat(15));
            p=_mm256_max_epu8(p,_mm256_subs_epu8(carry,ramp));
            h=_mm256_max_epu8(a,_mm256_subs_epu8(p,splat(openD)));
            _mm256_store_si256((V*)rows[i+1].h,h);
            _mm256_store_si256((V*)rows[i+1].ins,ins);
        }
        int d=half;
        for (int j=0;j<width;j++)
            if (rows[n].h[j]>rows[n].h[d] ||
                (rows[n].h[j]==rows[n].h[d] && abs(j-half)<abs(d-half))) d=j;
        int score=255-rows[n].h[d];
        if (score==255) return false;
        int end=n+d, match=0;
        back.ops.clear();
        for (int i=n;i>0;) {
            int val=rows[i].h[d];
            if (val==rows[i-1].h[d]-(q[i-1]==r[i+d-1]?0:w[i-1])) {
                --i; ++match;
                back.push(1,'M');
            } else if (val==rows[i].ins[d]) {
                int t=i;
                do {
                    --i; ++d; val+=extI;
                    if (d>=width) return false;
                } while (rows[i].h[d]-openI<val && i);
                back.push(t-i,match&&i?'I':'S');
            } else {
                int len=1;
                while (len<=d && rows[i].h[d-len]-openD-len!=val) ++len;
                if (len>d) return false;
                back.push(len,'D');
                d-=len;
            }
        }
        c.score=(2*match<n || match<min(n,25))?unreachable:score;
        c.shift=d-half; c.length=end-d;
        c.path=back.str(true);
        return true;
    }
#endif
    void band(Query& query,const Reference& ref,Site& c) {
        const int n=query.n;
        const char *q=query.data(c.rev);
        const Byte *weight=query.weight[c.rev].data();
        auto& chr=ref.ctg[c.id];
        const I64 base=c.start-half;
        int H[width+1],I[width+1];
        trace.resize(size_t(n)*width);
        for (int d=0;d<width;d++) {
            H[d]=(base+d>=chr.lo && base+d<=chr.hi)?0:unreachable;
            I[d]=unreachable;
        }
        H[width]=I[width]=unreachable;
        for (int i=0;i<n;i++) {
            Byte* ptr=trace.data()+size_t(i)*width;
            int D=unreachable,prev=unreachable;
            for (int d=0;d<width;d++) {
                I64 x=base+i+d;
                int ins=H[d+1]+openI;
                int del=prev+openD;
                int bits=(I[d+1]<ins?4:0)|(D<del?8:0);
                I[d]=min(I[d+1],ins)+extI;
                D=min(D,del)+extD;
                int cost=(x>=chr.lo && x<chr.hi)?
                    H[d]+(ref.seq[x]==q[i]?0:weight[i]):unreachable;
                if (I[d]<cost) { cost=I[d]; bits+=1; }
                if (D<cost) { cost=D; bits=(bits&12)+2; }
                if (x+1>chr.hi || x+1<chr.lo) cost=unreachable;
                H[d]=prev=cost;
                ptr[d]=bits;
            }
        }
        int d=half;
        for (int j=0;j<width;j++)
            if (H[j]<H[d] || (H[j]==H[d] && abs(j-half)<abs(d-half))) d=j;
        c.score=H[d];
        if (c.score>=unreachable) return;
        int end=n+d;
        int state=0,match=0;
        back.ops.clear();
        for (int i=n;i>0;) {
            Byte t=trace[size_t(i-1)*width+d];
            if (!state) state=t&3;
            if (state==1) {
                --i; ++d;
                state=(t&4)?1:0;
                back.push(1,match?'I':'S');
            } else if (state==2) {
                --d;
                state=(t&8)?2:0;
                back.push(1,'D');
            } else {
                --i; ++match;
                back.push(1,'M');
            }
        }
        c.shift=d-half; c.length=end-d;
        if (2*match<n || match<min(n,25)) c.score=unreachable;
        if (!back.ops.empty()) {
            if (back.ops.back().code=='I') back.ops.back().code='S';
            c.path=back.str(true);
        }
    }
    int eval(Query& query,const Reference& ref,Site& c) {
        if (c.score>=0) return c.score;
        const int n=query.n;
        auto& chr=ref.ctg[c.id];
        if (c.start>=chr.lo && c.start+n<=chr.hi) {
            const char *s=query.data(c.rev), *r=ref.seq.data()+c.start;
            auto w=query.weight[c.rev].data();
            int cost=0,p=-100,pp=-100;
            bool gap=false;
            for (int i=0;i<n;i++) if (s[i]!=r[i]) {
                cost+=w[i];
                gap|=i-p==1 || i-pp<=8;
                pp=p; p=i;
                if (gap && cost>=30) break;
            }
            if (!gap || cost<=15) {
                c.score=cost; c.length=n;
                return cost;
            }
        }
        #ifdef __AVX2__
        if (vectorBand(query,ref,c)) return c.score;
        #endif
        band(query,ref,c);
        return c.score;
    }
    Alignment result(Query& q,Site& c,int mapq) {
        if (c.score<0 || c.score>=unreachable || c.length<=0) return {};
        Alignment a;
        if (c.path.empty()) { appendNum(a.cigar,q.n); a.cigar+='M'; }
        else a.cigar=c.path;
        a.id=c.id; a.start=c.start+c.shift; a.end=a.start+c.length;
        a.rev=c.rev; a.mapq=mapq;
        return a;
    }
};
