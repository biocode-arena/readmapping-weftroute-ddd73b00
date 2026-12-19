#pragma once
#include "index.hpp"
#include "evidence.hpp"

struct SeedHits {
    MatchList list;
    int q;
    unsigned rev;
};
struct Insert {
    double mean=365,sd=110;
    int low=40,high=1200;
    void fit(vector<int>& lens) {
        int n=lens.size();
        if (n<48) return;
        sort(lens.begin(),lens.end());
        mean=lens[n/2];
        sd=max(8.0,(lens[3*n/4]-lens[n/4])/1.349);
        sd=max(sd,(lens[99*n/100]-lens[n/100])/5.2);
        low=max(20,int(mean-6*sd-20));
        high=int(mean+6*sd+40);
    }
    double prior(int span) const {
        double z=(span-mean)/sd;
        return min(z*z,26.0);
    }
};
inline I64 fragment(const Site& a,const Site& b,int na,int nb) {
    return a.rev?a.start+na-b.start:b.start+nb-a.start;
}

struct Ends {
    Query q;
    vector<Site> sites;
    vector<U64> hits;
    vector<SeedHits> lists;
    vector<int> order;
    int top=-1;
    int original=0;
    int threshold() const { return int(1.56*q.n)+16; }
    // Pack strand, approximate start (biased to include overhangs) and offset.
    static constexpr I64 bias=1<<24;
    static U64 key(I64 start,int offset,unsigned strand) {
        return (U64(strand)<<63) | (U64(start+bias)<<22) | unsigned(offset);
    }
    static I64 diag(U64 h) { return I64((h&INT64_MAX)>>22)-bias; }
    static int offset(U64 h) { return h&((1<<22)-1); }
    void find(const Index& idx,const Read& read) {
        q.load(read);
        sites.clear(); lists.clear(); hits.clear();
        top=-1;
        int few=0;
        idx.seeds.scan(read.seq.data(),q.n,[&](Word w) {
            auto a=idx.lookup(w.hash);
            if (a.count && a.count<=2048) {
                lists.push_back({a,w.offset,w.rev});
                few+=a.count<=16;
            }
        });
        int cap=few>=5?64:few>=2?256:2048;
        int total=0;
        for (auto& l:lists) if (l.list.count<=cap) total+=l.list.count;
        if (total>14000)
            sort(lists.begin(),lists.end(),[](auto& a,auto& b){return a.list.count<b.list.count;});
        for (auto& l:lists) {
            if (l.list.count>cap || hits.size()>14000) continue;
            for (int i=0;i<l.list.count;i++) {
                U64 v=l.list.p[i];
                unsigned rev=(v&1)^l.rev;
                int x=rev?q.n-idx.seeds.k-l.q:l.q;
                hits.push_back(key(Index::pos(v)-x,x,rev));
            }
        }
        sort(hits.begin(),hits.end());
        for (int i=0,j=0;i<int(hits.size());i=j) {
            int lo=q.n,hi=0,mx=0,run=0;
            I64 d=diag(hits[i]),best=d,last=d;
            bool rev=hits[i]>>63;
            int id=idx.ref.locate(d+offset(hits[i]));
            auto& chr=idx.ref.ctg[id];
            U64 limit=key(d+13,0,rev);
            for (;j<int(hits.size()) && hits[j]<limit;j++) {
                int x=offset(hits[j]); I64 y=diag(hits[j]);
                if (y+x<chr.lo || y+x>=chr.hi) break;
                lo=min(lo,x); hi=max(hi,x);
                run=last==y?run+1:1; last=y;
                if (run>mx) { mx=run; best=y; }
            }
            int support=min(j-i,min(mx*2,hi-lo+1));
            sites.push_back({best,id,rev,support,hi-lo});
        }
        auto stronger=[](const Site& a,const Site& b) {
            if (a.rank()!=b.rank()) return a.rank()>b.rank();
            if (a.start!=b.start) return a.start<b.start;
            return a.rev<b.rev;
        };
        if (sites.size()>768) {
            nth_element(sites.begin(),sites.begin()+768,sites.end(),stronger);
            sites.resize(768);
        }
        sort(sites.begin(),sites.end(),stronger);
        original=sites.size();
    }
    void assess(ShortAlign& dp,const Reference& ref,int i) {
        auto& c=sites[i];
        if (dp.eval(q,ref,c)<(top<0?unreachable:sites[top].score)) top=i;
    }
    void bestSingles(ShortAlign& dp,const Reference& ref,int limit) {
        for (int i=0;i<min(limit,original);i++) {
            if (top>=0 && i>=2 && sites[top].score<q.n &&
                sites[i].rank()<sites[top].rank()*0.25) break;
            assess(dp,ref,i);
        }
    }
    // Rank is helpful for extension; coordinate order is used to join mates.
    void sorted(int n) {
        order.resize(n);
        iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int a,int b){return sites[a].start<sites[b].start;});
    }
};

struct Rescue {
    // Local 7-mer index. A sparse clear makes this cheap for short mates.
    static constexpr int k=7,mask=(1<<(2*k))-1;
    array<int,mask+1> table{};
    vector<int> link, used, votes;
    template<class F> static void words(const char* seq,int n,F store) {
        int w=0,run=0;
        for (int j=0;j<n;j++) {
            int b=dna.bases[Byte(seq[j])];
            if (b>=4) { run=0; continue; }
            w=((w<<2)|b)&mask;
            if (++run>=k) store(w,j+1-k);
        }
    }
    void add(const Reference& ref,const Insert& model,const Site& anchor,int len,Ends& target) {
        const auto& ctg=ref.ctg[anchor.id];
        int n=target.q.n;
        I64 start=anchor.rev?anchor.start+len-model.high:anchor.start+model.low-n;
        I64 stop=anchor.rev?anchor.start+len-model.low:anchor.start+model.high-n;
        start=max(start,ctg.lo-10); stop=min(stop,ctg.hi-n+10);
        if (start>stop || stop-start>100000) return;
        const char* s=target.q.data(!anchor.rev);
        link.resize(n+1);
        used.clear();
        words(s,n,[&](int w,int j) {
            link[j+1]=table[w]; table[w]=j+1;
            used.push_back(w);
        });
        votes.assign(stop-start+1,0);
        I64 a=max(ctg.lo,start),b=min(ctg.hi,stop+n);
        words(ref.seq.data()+a,b-a,[&](int w,int j) {
            for (int x=table[w];x;x=link[x]) {
                I64 v=a+j-(x-1)-start;
                if (v>=0 && v<int(votes.size())) ++votes[v];
            }
        });
        for (int w:used) table[w]=0;
        int emitted=0;
        for (int iter=0;iter<7 && emitted<3;iter++) {
            int x=max_element(votes.begin(),votes.end())-votes.begin();
            if (votes[x]<2) break;
            Site c{start+x,anchor.id,!anchor.rev,0,0};
            bool covered=false;
            for (auto& p:target.sites)
                if (p.close(c,8)) { covered=true; break; }
            if (!covered) { target.sites.push_back(c); ++emitted; }
            fill(votes.begin()+max(x-8,0),votes.begin()+min(x+9,int(votes.size())),0);
        }
    }
};

struct PairHit {
    int i,j;
    double score;
};
struct ShortMapper {
    const Index& idx;
    Ends a,b;
    ShortAlign dp;
    Rescue rescue;
    vector<PairHit> pairs;
    explicit ShortMapper(const Index& index):idx(index) {}

    int sample(const Read& x,const Read& y) {
        a.find(idx,x); b.find(idx,y);
        for (auto t:{&a,&b})
            if (t->sites.empty() || t->sites[0].support<3 ||
               (t->sites.size()>1 && t->sites[0].rank()<1.6*t->sites[1].rank())) return -1;
        auto &u=a.sites[0],&v=b.sites[0];
        if (u.id!=v.id || u.rev==v.rev) return -1;
        I64 span=fragment(u,v,a.q.n,b.q.n);
        return span>0 && span<50000?span:-1;
    }

    void join(const Insert& model) {
        pairs.clear();
        int n=a.sites.size(),m=b.sites.size();
        if (!n || !m) return;
        bool sweep=n*m>192;
        if (sweep) { a.sorted(n); b.sorted(m); }
        int lo=0;
        for (int ii=0;ii<n;++ii) {
            int i=sweep?a.order[ii]:ii;
            Site& x=a.sites[i];
            I64 radius=model.high+max(a.q.n,b.q.n);
            if (sweep) while (lo<m && b.sites[b.order[lo]].start<x.start-radius) ++lo;
            for (int jj=lo;jj<m;jj++) {
                int j=sweep?b.order[jj]:jj;
                Site& y=b.sites[j];
                if (sweep && y.start>x.start+radius) break;
                if (x.rev==y.rev || x.id!=y.id) continue;
                I64 span=fragment(x,y,a.q.n,b.q.n);
                if (span<model.low || span>model.high) continue;
                pairs.push_back({i,j,model.prior(span)*0.15-x.rank()-y.rank()});
            }
        }
        if (pairs.size()>192) {
            partial_sort(pairs.begin(),pairs.begin()+192,pairs.end(),
                         [](auto& x,auto& y){return x.score<y.score;});
            pairs.resize(192);
        }
        for (auto& p:pairs) {
            a.assess(dp,idx.ref,p.i);
            b.assess(dp,idx.ref,p.j);
            Site &x=a.sites[p.i],&y=b.sites[p.j];
            I64 span=x.rev?x.start+x.shift+x.length-y.start-y.shift:
                           y.start+y.shift+y.length-x.start-x.shift;
            p.score=x.score+y.score+model.prior(span);
        }
        sort(pairs.begin(),pairs.end(),[](auto& x,auto& y){return x.score<y.score;});
    }

    bool valid() const {
        if (pairs.empty()) return false;
        const auto& p=pairs.front();
        return a.sites[p.i].score<a.threshold() && b.sites[p.j].score<b.threshold();
    }
    void recover(const Insert& model,Ends& left,Ends& right) {
        if (left.top<0) return;
        int first=left.sites[left.top].score;
        if (first>=left.threshold()) return;
        int count=0;
        for (int i=-1;i<min(16,left.original);i++) {
            if (i==left.top) continue;
            Site& p=left.sites[i<0?left.top:i];
            if (p.score<0 || p.score>first+12) continue;
            rescue.add(idx.ref,model,p,left.q.n,right);
            if (++count==5) break;
        }
    }

    Alignment decide(Ends& side,int which) {
        bool paired=which>=0;
        int win=paired?(which?pairs[0].j:pairs[0].i):side.top;
        if (win<0) return {};
        Site& s=side.sites[win];
        if (s.score>=side.threshold()) return {};
        double mass=0,other=0;
        int radius=min(24,side.q.n/4);
        if (paired) {
            for (auto& p:pairs) {
                if (p.score-pairs[0].score>36) break;
                int j=which?p.j:p.i;
                double w=exp(-0.5*(p.score-pairs[0].score));
                mass+=w;
                if (!side.sites[j].close(s,radius)) other+=w;
            }
        } else {
            for (auto& t:side.sites) if (t.score>=0 && t.score<=s.score+36) {
                double w=exp(-0.5*(t.score-s.score));
                mass+=w;
                if (!t.close(s,radius)) other+=w;
            }
        }
        double err=other/mass;
        if (err>0.54) return {};
        int mq=err>0.44?0:min(60,int(-10*log10(err+1e-9)+0.5));
        if (!paired) mq=min(mq,s.support>=3?45:24);
        mq=min(mq,max(0,side.threshold()-s.score));
        return dp.result(side.q,s,mq);
    }
    vector<U64> observations;
    vector<evidence::Span> spans;
    void collect(Ends& side,int i) {
        if (side.sites.size()<2 || side.sites[1].support<2) return;
        auto& s=side.sites[i];
        spans.push_back({s.start+s.shift,s.start+s.shift+s.length});
        evidence::differences(side.q,side.sites[i],idx.ref,[&](U64 k) {
            observations.push_back(k);
        });
    }

    bool defer(const Read& x,const Read& y,unique_ptr<evidence::Case>& held) {
        auto best=pairs.front();
        // Defer near ties, keeping the full pair and plausible alternatives.
        constexpr double margin=8.25;
        if (pairs.size()==1 || pairs[1].score>best.score+margin) {
            collect(a,best.i); collect(b,best.j);
            return false;
        }
        auto& u=a.sites[best.i]; auto& v=b.sites[best.j];
        if (u.close(a.sites[pairs[1].i],a.q.n/4) || v.close(b.sites[pairs[1].j],b.q.n/4)) return false;
        if (pairs.size()>32 && pairs[32].score<=best.score+margin) return false;
        held=make_unique<evidence::Case>();
        held->a=x; held->b=y;
        for (auto& p:pairs) {
            if (p.score>best.score+margin) break;
            Site& l=a.sites[p.i]; Site& r=b.sites[p.j];
            if (l.score>=a.threshold() || r.score>=b.threshold()) continue;
            int first=held->keys.size();
            auto add=[&](U64 k){held->keys.push_back(k);};
            evidence::differences(a.q,l,idx.ref,add);
            evidence::differences(b.q,r,idx.ref,add);
            auto begin=held->keys.begin()+first;
            sort(begin,held->keys.end());
            held->keys.erase(unique(begin,held->keys.end()),held->keys.end());
            held->candidates.push_back({dp.result(a.q,l,0),dp.result(b.q,r,0),
                                        p.score,first,int(held->keys.size())});
        }
        return true;
    }
    void map(const Read& x,const Read& y,const Insert& model,string& out,
             unique_ptr<evidence::Case>& pending) {
        a.find(idx,x); b.find(idx,y);
        join(model);
        if (!valid() || pairs.front().score>1.1*(a.q.n+b.q.n)
                     || (pairs.front().i>1 && pairs.front().j>1)) {
            a.bestSingles(dp,idx.ref,24); b.bestSingles(dp,idx.ref,24);
            if (!valid() || (a.top>=0 && b.top>=0 &&
                pairs.front().score>a.sites[a.top].score+b.sites[b.top].score+15)) {
                recover(model,a,b); recover(model,b,a);
                join(model);
            }
        }
        bool concordant=valid();
        if (concordant && a.top>=0 && b.top>=0 &&
            pairs.front().score>a.sites[a.top].score+b.sites[b.top].score+36) concordant=false;
        if (concordant && defer(x,y,pending)) return;
        auto u=decide(a,concordant?0:-1);
        auto v=decide(b,concordant?1:-1);
        bool proper=concordant && u.mapped() && v.mapped();
        emit(out,idx.ref,x,u,&v,64,proper); emit(out,idx.ref,y,v,&u,128,proper);
    }
};
