#pragma once
#include "index.hpp"
#include "gaps.hpp"

struct LongMapper {
    const Index& idx;
    bool accurate;
    explicit LongMapper(const Index& index,bool hifi):idx(index),accurate(hifi) {}
    struct List { MatchList hits; Word seed; };
    struct Hit {
        I64 diag;
        int q, group;
        I64 r() const { return diag+q; }
    };
    struct Bin { int begin,end; U64 occupied; };
    struct Peak { int begin,end,rank; };
    struct Node { int score,prev; };
    struct Segment { I64 r; int q,len; };
    struct Chain {
        int group,score;
        I64 origin;
        vector<Segment> pieces;
    };
    struct Placed {
        Alignment a;
        int edits,support;
    };
    vector<List> lists;
    vector<Hit> hits,local;
    vector<Bin> bins;
    vector<Peak> peaks;
    vector<Node> dp;
    vector<Segment> path;
    vector<Chain> chains;
    vector<Placed> results;
    GapAlign gaps;
    Runs ops;
    string flipped;

    // Limit hit expansion by admitting low multiplicities first.
    void collect(const string& s) {
        int n=s.size(),k=idx.seeds.k;
        const int maxFreq=2048;
        int budget=min<I64>(400000,2048+I64(n)*2);
        lists.clear();
        array<I64,12> weight{};
        auto level=[](unsigned v) {return 31-__builtin_clz(v);};
        idx.seeds.scan(s.data(),n,[&](Word x){
            auto v=idx.lookup(x.hash);
            if (!v.count || v.count>maxFreq) return;
            lists.push_back({v,x});
            weight[level(v.count)]+=v.count;
        });
        int cut=-1;
        I64 sum=0;
        while (cut<11 && sum+weight[cut+1]<=budget) sum+=weight[++cut];
        // In nearly uniform repeats, spread samples over the query instead
        // of using the entire budget at the first few offsets.
        int sparse=cut+1;
        I64 remaining=budget-sum;
        I64 rem=sparse<12?weight[sparse]/2:0;
        hits.clear();
        for (auto& u:lists) {
            int f=level(u.hits.count);
            if (f>cut) {
                if (f!=sparse) continue;
                rem+=remaining;
                if (rem<weight[f]) continue;
                rem-=weight[f];
            }
            for (int j=0;j<u.hits.count;j++) {
                U64 v=u.hits.p[j]; int rev=(v&1)^u.seed.rev;
                int x=rev?n-k-u.seed.offset:u.seed.offset;
                I64 pos=Index::pos(v);
                hits.push_back({pos-x,x,2*idx.ref.locate(pos)+rev});
            }
        }
        sort(hits.begin(),hits.end(),[](const Hit& a,const Hit& b) {
            if (a.group!=b.group) return a.group<b.group;
            if (a.diag!=b.diag) return a.diag<b.diag;
            return a.q<b.q;
        });
    }

    // Count occupied query blocks in overlapping diagonal intervals. An
    // isolated high-copy segment should not outvote a much longer match.
    void cluster(int n) {
        bins.clear(); peaks.clear();
        int width=32+n/(accurate?40:14);
        int unit=(n+63)/64;
        for (int i=0,j;i<int(hits.size());i=j) {
            U64 covered=0;
            for (j=i;j<int(hits.size()) && hits[j].group==hits[i].group &&
                     hits[j].diag<hits[i].diag+width;++j)
                covered |= U64(1)<<(hits[j].q/unit);
            bins.push_back({i,j,covered});
        }
        for (int i=0;i<int(bins.size());i++) {
            Bin b=bins[i];
            if (i+1<int(bins.size()) && hits[b.end].group==hits[b.begin].group &&
                hits[b.end].diag<hits[b.begin].diag+2*width) {
                b.end=bins[i+1].end; b.occupied|=bins[i+1].occupied;
            }
            int span=__builtin_popcountll(b.occupied),count=b.end-b.begin;
            if (n>=750 && count<2) continue;
            int rank=10*span+min(count,span*(2+unit/(idx.seeds.w+1)));
            peaks.push_back({b.begin,b.end,rank});
        }
        auto cmp=[](const Peak& a,const Peak& b){
            return a.rank!=b.rank?a.rank>b.rank:a.begin<b.begin;
        };
        if (peaks.size()>32) {
            nth_element(peaks.begin(),peaks.begin()+32,peaks.end(),cmp);
            peaks.resize(32);
        }
        sort(peaks.begin(),peaks.end(),cmp);
    }

    void chain(const Peak& b,int n) {
        int k=idx.seeds.k;
        local.assign(hits.begin()+b.begin,hits.begin()+b.end);
        sort(local.begin(),local.end(),[](const Hit& a,const Hit& b){
            return a.q!=b.q?a.q<b.q:a.diag<b.diag;
        });
        dp.resize(local.size());
        int last=0,top=0;
        // Reward newly covered query bases and penalize diagonal changes.
        // Overlapping words can extend the chain only along the same diagonal.
        for (int i=0;i<int(local.size());++i) {
            auto& t=local[i];
            Node best{4*k,-1};
            for (int j=i-1;j>=max(i-72,0);--j) {
                const auto& u=local[j];
                int dq=t.q-u.q;
                if (!dq || dp[j].score+4*k<=best.score) continue;
                int dr=t.r()-u.r();
                int delta=abs(dr-dq);
                if (dr<=0 || (delta && min(dq,dr)<k) || delta>192+max(dr,dq)/2) continue;
                int loss=delta?4+2*(31-__builtin_clz(unsigned(delta)))+min(delta,240)/2:0;
                int val=dp[j].score+4*min(k,dq)-loss;
                if (val>best.score) best={val,j};
                if (best.score==top+4*k) break;
            }
            dp[i]=best;
            if (best.score>top) { last=i; top=best.score; }
        }
        if (top<4*k+4 && n>=750) return;
        path.clear();
        for (int i=last;i>=0;i=dp[i].prev) {
            Hit& t=local[i];
            if (!path.empty() && path.back().q<=t.q+k && path.back().r-path.back().q==t.diag) {
                Segment& s=path.back();
                s.len+=s.q-t.q; s.q=t.q; s.r=t.r();
            } else path.push_back({t.r(),t.q,k});
        }
        reverse(path.begin(),path.end());
        auto& middle=path[path.size()/2];
        I64 origin=middle.r-middle.q;
        int group=local.front().group;
        for (auto& c:chains) {
            if (c.group==group && abs(c.origin-origin)<=max(16,n/5)) {
                if (top>c.score) c={group,top,origin,path};
                return;
            }
        }
        chains.push_back({group,top,origin,path});
    }

    void refine(const string& s,const Chain& c) {
        const int n=s.size(),id=c.group/2;
        bool rev=c.group&1;
        if (rev && flipped.empty()) revcomp(s,flipped);
        const char *q=rev?flipped.data():s.data(), *r=idx.ref.seq.data();
        auto& chr=idx.ref.ctg[id];
        auto& first=c.pieces.front();
        int extension=min(4096,max(1024,n/4));
        int front=min(first.q,extension),clip=first.q-front;
        int left=min<I64>(first.r-chr.lo,front+front/3+24);
        ops.ops.clear();
        ops.push(clip,'S');
        auto lead=gaps.prefix(q+clip,front,r+first.r-left,left,ops);
        I64 start=first.r-lead.ref,rx=first.r;
        int qx=first.q,edits=lead.edits+clip;
        for (const auto& a:c.pieces) {
            if (a.r<rx || a.q<qx || a.r+a.len>chr.hi || a.q+a.len>n) return;
            if (a.r>rx || a.q>qx) {
                auto diff=gaps.bridge(q+qx,a.q-qx,r+rx,a.r-rx,false,ops);
                edits+=diff.edits;
            }
            ops.push(a.len,'M');
            rx=a.r+a.len; qx=a.q+a.len;
        }
        int tail=min(n-qx,extension),right=min<I64>(chr.hi-rx,tail+tail/3+24);
        auto end=gaps.bridge(q+qx,tail,r+rx,right,true,ops);
        int rest=n-qx-tail;
        ops.push(rest,'S');
        edits+=end.edits+rest;
        int matched=0;
        for (auto op:ops.ops) if (op.code=='M') matched+=op.len;
        if (matched*2<n || edits>(accurate?0.25:0.36)*n) return;
        if (ops.ops.front().code=='I') ops.ops.front().code='S';
        if (ops.ops.back().code=='I') ops.ops.back().code='S';
        Alignment a{id,start,rx+end.ref,rev,0,ops.str()};
        results.push_back({move(a),edits,c.score/4});
    }

    Alignment find(const Read& read) {
        const string& s=read.seq;
        int n=s.size();
        collect(s);
        cluster(n);
        chains.clear(); flipped.clear(); results.clear();
        for (auto& peak:peaks) {
            if (!chains.empty() && peak.rank*4<peaks.front().rank) break;
            chain(peak,n);
        }
        sort(chains.begin(),chains.end(),[](const Chain& a,const Chain& b) {
            if (a.score!=b.score) return a.score>b.score;
            if (a.group!=b.group) return a.group<b.group;
            return a.origin<b.origin;
        });
        int tested=0;
        for (auto& c:chains) {
            if (!results.empty() && c.score*2<chains.front().score) break;
            if (++tested>12) break;
            refine(s,c);
        }
        if (results.empty()) return {};
        stable_sort(results.begin(),results.end(),[](const Placed& a,const Placed& b) {
            return a.edits<b.edits;
        });
        auto& best=results.front();
        double other=0;
        for (size_t i=1;i<results.size();i++) {
            int delta=results[i].edits-best.edits;
            double scale=accurate?3.6:2.1;
            other+=exp(-scale*delta);
        }
        if (other>1.2) return {};
        int mq=other>=0.8?0:min(60,int(10*log10(1+1.0/(other+1e-9))+0.5));
        int cap=min(60,max(0,(best.support-idx.seeds.k)*2+12));
        if (best.edits*10>n*3) cap=min(cap,25);
        best.a.mapq=min(mq,cap);
        return move(best.a);
    }
    void map(const Read& read,string& out) {
        auto a=find(read);
        emit(out,idx.ref,read,a);
    }
};
