#pragma once
#include "align.hpp"

// A short fragment may fall entirely inside a repeat. Independently
// positioned fragments crossing the repeat boundary can still tell copies
// apart, if they share a non-reference allele with this fragment.
namespace evidence {
template<class F> void differences(Query& q,const Site& site,const Reference& ref,F emitKey) {
    I64 r=site.start+site.shift;
    auto s=q.data(site.rev);
    const auto& w=q.weight[site.rev];
    int i=0;
    auto aligned=[&](int n){
        for (int j=0;j<n;j++,i++,r++) {
            if (s[i]!=ref.seq[r] && w[i]>=7 && dna.bases[Byte(s[i])]<4)
                emitKey((U64(r)<<16)+1+dna.bases[Byte(s[i])]);
        }
    };
    if (site.path.empty()) { aligned(q.n); return; }
    int len=0;
    for (char c:site.path) {
        if (c>='0' && c<='9') { len=len*10+(c-'0'); continue; }
        if (c=='M') aligned(len);
        if (c=='S') i+=len;
        if (c=='I') {
            unsigned h=len;
            for (int j=0;j<len;j++) h=5*h+dna.bases[Byte(s[i+j])];
            emitKey((U64(r)<<16)+32768+(h&32767));
            i+=len;
        }
        if (c=='D') { emitKey((U64(r)<<16)+8+len); r+=len; }
        len=0;
    }
}
struct Span { I64 lo,hi; };
// Track both matches and conflicts with earlier fragments. Allocate
// counters only for tiles touched by the ambiguous candidate list.
struct Coverage {
    struct Tile {
        U64 present[4]{},variable[4]{};
        Byte total[256]{},alt[256]{};
    };
    // Repeatedly observed differences estimate how informative an
    // overlapping stretch of reference agreement is in this library.
    double agreement=0,variation=0;
    void calibrate() {
        I64 recurrent=0,depth=0;
        for (auto& t:tiles) for (int i=0;i<256;i++) {
            int n=t.total[i];
            if (n>=2 && n<=32) {
                depth+=n;
                if (t.alt[i]>=2) recurrent+=t.alt[i];
            }
        }
        agreement=min(0.035,1.9*recurrent/(depth+2500.0));
        variation=min(1.0,agreement/0.021);
    }
    vector<int> index;
    vector<Tile> tiles;
    explicit Coverage(size_t len):index(1+(len>>8),-1) {}
    int at(I64 x) const { return index[x>>8]; }
    void enable(const Alignment& a) {
        for (I64 i=a.start>>8;i<=((a.end-1)>>8);i++) {
            if (index[i]<0 && tiles.size()<131072) {
                index[i]=tiles.size();
                tiles.emplace_back();
            }
        }
    }
    void cover(I64 lo,I64 hi,int inc=1) {
        for (I64 i=lo;i<hi;) {
            int id=at(i);
            I64 end=min(hi,(i|255)+1);
            if (id>=0) {
                auto& tile=tiles[id];
                for (;i<end;i++) {
                    int p=i&255;
                    if (tile.total[p]<250) tile.total[p]+=inc;
                    if (tile.total[p]) tile.present[p>>6]|=1ULL<<(p&63);
                    else tile.present[p>>6]&=~(1ULL<<(p&63));
                }
            }
            i=end;
        }
    }
    void mark(U64 key,int inc=1) {
        I64 x=key>>16;
        if (at(x)<0) return;
        auto& tile=tiles[at(x)];
        int p=x&255;
        if (tile.alt[p]<250) tile.alt[p]+=inc;
        if (tile.alt[p]) tile.variable[p>>6]|=1ULL<<(p&63);
        else tile.variable[p>>6]&=~(1ULL<<(p&63));
    }
    int reference(I64 x) const {
        if (at(x)<0) return 0;
        const auto& t=tiles[at(x)];
        return max(0,t.total[x&255]-t.alt[x&255]);
    }
    double consistency(const Alignment& a,const U64* first,const U64* last) const {
        int shared=0;
        double penalty=0;
        for (I64 i=a.start;i<a.end;) {
            int id=at(i);
            I64 x=i&~63LL;
            I64 end=min(x+64,a.end);
            if (id>=0) {
                const Tile& t=tiles[id];
                int w=(i>>6)&3;
                U64 range=(~0ULL<<(i-x))&(~0ULL>>(x+64-end));
                shared+=__builtin_popcountll(range&t.present[w]);
                U64 bits=range&t.variable[w];
                while (bits) {
                    int k=__builtin_ctzll(bits);
                    bits&=bits-1;
                    I64 pos=x+k;
                    while (first!=last && I64(*first>>16)<pos) ++first;
                    if (first!=last && I64(*first>>16)==pos) continue;
                    int alt=t.alt[pos&255],ref=t.total[pos&255]-alt;
                    if (alt>ref) penalty+=alt>1?6.0:2.0*variation;
                    else if (alt==ref) penalty+=0.55*variation;
                }
            }
            i=end;
        }
        return penalty-agreement*shared;
    }
};
struct Table {
    static constexpr U64 mask=(1ULL<<56)-1;
    vector<U64> slots;
    explicit Table(size_t estimate) {
        size_t size=1024;
        while (size<estimate*2) size*=2;
        slots.resize(size);
    }
    size_t locate(U64 key) const {
        size_t pos=((key*0x9e3779b97f4a7c15ULL)>>18)&(slots.size()-1);
        while (slots[pos] && (slots[pos]&mask)!=key) pos=(pos+1)&(slots.size()-1);
        return pos;
    }
    void add(U64 key,int inc=1) {
        U64& value=slots[locate(key)];
        if ((value>>56)<250) value=(value?value:key)+inc*(1ULL<<56);
    }
    int count(U64 key) const { return slots[locate(key)]>>56; }
};
struct Choice {
    Alignment a,b;
    double score;
    int begin=0,end=0;
};
struct Case {
    Read a,b;
    vector<Choice> candidates;
    vector<U64> keys;
    int best=-1;
    double error=1;
    bool done=false;
    size_t bytes() const {
        return sizeof(Case)+candidates.capacity()*(sizeof(Choice)+32)+keys.capacity()*8+
               2*(a.seq.size()+b.seq.size())+a.name.size()+b.name.size();
    }
    void evaluate(const Table& table,const Coverage& cov) {
        double opt=1e18,sum=0;
        for (int j=0;j<int(candidates.size());j++) {
            auto& c=candidates[j];
            double value=c.score;
            const U64* first=keys.empty()?nullptr:keys.data()+c.begin;
            const U64* last=keys.empty()?nullptr:keys.data()+c.end;
            value+=cov.consistency(c.a,first,last)+cov.consistency(c.b,first,last);
            for (int k=c.begin;k<c.end;k++) {
                int obs=table.count(keys[k]);
                int ref=cov.reference(keys[k]>>16);
                bool gap=(keys[k]&65535)>4;
                if (!obs) {
                    if (ref) value+=cov.variation*(gap?4.0:2.0);
                } else if (obs>ref) value-=gap?(obs>=2?13:10):(obs>=2?9:7);
                else value-=obs==ref?3.5:1.0;
            }
            if (value<opt) {
                sum=1+sum*exp((value-opt)*0.5); opt=value; best=j;
            } else sum+=exp((opt-value)*0.5);
        }
        error=1-1/sum;
    }
    void write(const Reference& ref,string& dst) {
        Alignment x,y;
        if (best>=0 && error<=0.54) {
            auto& c=candidates[best];
            x=move(c.a); y=move(c.b);
            // Shared evidence is correlated. Compress the score range
            // for placements that depended on other fragments.
            int mq=error>0.44?0:min(24,int(-7.5*log10(error+1e-8)+0.5));
            x.mapq=y.mapq=mq;
        }
        emit(dst,ref,a,x,&y,64,x.mapped());
        emit(dst,ref,b,y,&x,128,x.mapped());
    }
};
struct Pool {
    vector<unique_ptr<Case>> batch,held;
    vector<U64> observations;
    vector<Span> spans;
    size_t bytes=0,possible=0;
    explicit Pool(int n):batch(n) {}
    void merge(int n) {
        for (int i=0;i<n;i++) if (batch[i]) {
            bytes+=batch[i]->bytes();
            int biggest=0;
            for (auto& c:batch[i]->candidates) biggest=max(biggest,c.end-c.begin);
            possible+=biggest;
            held.push_back(move(batch[i]));
        }
    }
    bool full() const { return bytes>(128U<<20) || observations.size()>(4U<<20) || spans.size()>(2U<<20); }
    void finish(const Reference& ref,int threads,ostream& sam) {
        if (!held.empty()) {
            Table table(observations.size()+possible);
            Coverage cov(ref.seq.size());
            for (auto& rec:held) for (auto& c:rec->candidates) {
                cov.enable(c.a); cov.enable(c.b);
            }
            for (auto s:spans) cov.cover(s.lo,s.hi);
            for (U64 key:observations) { table.add(key); cov.mark(key); }
            cov.calibrate();
            for (int pass=0;pass<36;pass++) {
                #pragma omp parallel for num_threads(threads) schedule(dynamic,64)
                for (int i=0;i<int(held.size());++i) {
                    auto& rec=*held[i];
                    if (!rec.done) rec.evaluate(table,cov);
                }
                int added=0;
                for (auto& item:held) {
                    auto& rec=*item;
                    if (rec.done || rec.error>(pass<22?0.0006:pass<31?0.008:0.028)) continue;
                    auto& c=rec.candidates[rec.best];
                    cov.cover(c.a.start,c.a.end); cov.cover(c.b.start,c.b.end);
                    for (int i=c.begin;i<c.end;i++) { table.add(rec.keys[i]); cov.mark(rec.keys[i]); }
                    rec.done=true;
                    ++added;
                }
                if (!added) { if (pass<22) pass=21; else if (pass<31) pass=30; else break; }
            }
            // Reassess against the assembled evidence, excluding each
            // fragment from its own pileup. Keep the pileup fixed.
            for (auto& item:held) {
                auto& rec=*item;
                if (!rec.done) { rec.evaluate(table,cov); continue; }
                const auto& c=rec.candidates[rec.best];
                auto change=[&](int sign) {
                    cov.cover(c.a.start,c.a.end,sign); cov.cover(c.b.start,c.b.end,sign);
                    for (int i=c.begin;i<c.end;i++) {
                        table.add(rec.keys[i],sign); cov.mark(rec.keys[i],sign);
                    }
                };
                change(-1);
                rec.evaluate(table,cov);
                change(1);
            }
            string out;
            for (auto& item:held) {
                out.clear(); item->write(ref,out);
                sam<<out;
            }
        }
        observations.clear(); spans.clear(); held.clear(); bytes=possible=0;
    }
};
}
