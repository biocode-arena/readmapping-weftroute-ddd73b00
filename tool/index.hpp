#pragma once
#include "common.hpp"

struct Word {
    U64 hash;
    int offset;
    unsigned rev;
};
struct Seeds {
    int k,w;
    static inline U64 mix(U64 v) {
        v ^= v>>19;
        v *= 0x9e3779b97f4a7c15ULL;
        v ^= v>>31;
        v *= 0xd6e8feb86659fd93ULL;
        return v^(v>>28);
    }
    template<class F>
    inline void scan(const char* s,int n,F save) const {
        U64 f=0,r=0,mask=(1ULL<<(2*k))-1;
        int shift=2*k-2, run=0;
        Word ring[64], best{0,-1,0};
        int prev=-1;
        for (int i=0;i<n;i++) {
            unsigned b=dna.bases[Byte(s[i])];
            if (b>=4) { run=0; best.offset=-1; continue; }
            f=((f<<2)|b)&mask;
            r=(r>>2)|(U64(3-b)<<shift);
            if (++run<k) continue;
            int j=i+1-k;
            Word t{mix(min(f,r)),j,r<f};
            ring[j&63]=t;
            if (best.offset<0 || U32(t.hash)<U32(best.hash)) best=t;
            else if (best.offset<=j-w) {
                best=t;
                for (int u=j-1;u>j-w;--u) {
                    Word a=ring[u&63];
                    if (U32(a.hash)<=U32(best.hash)) best=a;
                }
            }
            if (run>=k+w-1 && best.offset!=prev) {
                save(best);
                prev=best.offset;
            }
        }
    }
};

struct MatchList {
    const U64* p;
    int count;
};
struct Index {
    const Reference& ref;
    Seeds seeds;
    // The shard supplies 10 bits of the fingerprint. Each stored word
    // packs 30 more fingerprint bits, the 33-bit coordinate and strand.
    static constexpr int split=10, shards=1<<split, tagBits=30, shift=64-tagBits;
    static constexpr U64 mask=(1ULL<<shift)-1;
    int bits;
    vector<U32> offsets;
    unique_ptr<U64[]> hits;
    static U64 pos(U64 v) { return (v&mask)>>1; }
    static U64 tag(U64 h) { return (h<<split)&~mask; }
    explicit Index(const Reference& r,Seeds param,int threads) : ref(r), seeds(param) {
        U64 len=r.seq.size();
        constexpr int step=1<<19;
        int blocks=(len+step-1)/step;
        int nt=min(threads,blocks);
        vector<vector<vector<U64>>> part(nt,vector<vector<U64>>(shards));
        #pragma omp parallel num_threads(nt)
        {
            auto& rows=part[omp_get_thread_num()];
            for (auto& v:rows) v.reserve(len*2.2/nt/(seeds.w+1)/shards+16);
            #pragma omp for schedule(static)
            for (int j=0;j<blocks;j++) {
                U64 start=U64(j)*step;
                // Give each block the context for its last complete window.
                int n=min<U64>(step+seeds.w+seeds.k-2,len-start);
                seeds.scan(r.seq.data()+start,n,[&](Word t) {
                    auto& dest=rows[t.hash>>(64-split)];
                    dest.push_back(tag(t.hash)|((start+t.offset)<<1)|t.rev);
                });
            }
        }
        vector<U64> bound(shards+1);
        for (int i=0;i<shards;i++) {
            U64 count=0;
            for (auto& m:part) count+=m[i].size();
            bound[i+1]=bound[i]+count;
        }
        if (bound.back()>=UINT32_MAX) throw runtime_error("too many reference anchors");
        bits=split+1;
        while ((2ULL<<bits)<bound.back()) ++bits;
        offsets.resize((1ULL<<bits)+1);
        offsets.back()=bound.back();
        hits.reset(new U64[bound.back()+1]);
        int low=bits-split, div=64-low;
        #pragma omp parallel for num_threads(threads) schedule(dynamic,4)
        for (int i=0;i<shards;++i) {
            U32 *beg=offsets.data()+(U64(i)<<low);
            for (auto& m:part)
                for (U64 v:m[i]) ++beg[v>>div];
            U32 total=bound[i];
            for (int u=0;u<(1<<low);++u) { total+=beg[u]; beg[u]=total; }
            for (auto& m:part) {
                for (U64 v:m[i]) hits[--beg[v>>div]]=v;
                vector<U64>().swap(m[i]);
            }
            U32 end=total;
            for (int u=(1<<low)-1;u>=0;--u) {
                U32 begin=beg[u];
                if (end-begin>1) sort(hits.get()+begin,hits.get()+end);
                end=begin;
            }
        }
    }
    inline MatchList lookup(U64 h) const {
        U32 bucket=h>>(64-bits);
        const U64 *a=hits.get()+offsets[bucket], *b=hits.get()+offsets[bucket+1];
        U64 target=tag(h);
        if (b-a>24) {
            a=lower_bound(a,b,target);
            b=upper_bound(a,b,target|mask);
            return {a,int(b-a)};
        }
        while (a<b && *a<target) ++a;
        const U64 *first=a;
        while (a<b && *a<=(target|mask)) ++a;
        return {first,int(a-first)};
    }
};
