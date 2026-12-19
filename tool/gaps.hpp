#pragma once
#include "align.hpp"

// Align two intervals between exact anchors. The same routine is used
// outwards from a terminal anchor with a free reference endpoint.
struct GapAlign {
    struct Cell { int reach, trail; };
    struct Stats { int ref, edits; };
    vector<Cell> cells;
    Runs back;
    string leftQ,leftR;
    static int equalRun(const char* q,const char* r,int n) {
        int x=0;
        while (n-x>=8) {
            U64 a,b;
            memcpy(&a,q+x,8); memcpy(&b,r+x,8);
            if (a!=b) {
#if __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
                return x+(__builtin_ctzll(a^b)>>3);
#else
                return x+(__builtin_clzll(a^b)>>3);
#endif
            }
            x+=8;
        }
        while (x<n && q[x]==r[x]) ++x;
        return x;
    }
    // In edit layer e, cells[e*e + e + d] records the furthest query
    // coordinate on diagonal d = query - reference. 'trail' packs the
    // edit entering this diagonal and the following run of exact matches.
    Stats wave(const char* q,int n,const char* r,int m,bool freeEnd,int limit,Runs& path) {
        if (!freeEnd && abs(n-m)>limit) return {-1,0};
        if (cells.size()<size_t((limit+1)*(limit+1))) cells.resize((limit+1)*(limit+1));
        int start=equalRun(q,r,min(n,m));
        cells[0]={start,4*start};
        if (start==n && (freeEnd || n==m)) { path.push(n,'M'); return {n,0}; }
        for (int e=1;e<=limit;e++) {
            Cell *cur=cells.data()+e*e+e,*prev=cur-2*e;
            int endD=e+1;
            for (int d=-e;d<=e;d++) {
                int i=-1,op=0;
                if (d>-e && d<e) {
                    int p=prev[d].reach;
                    if (p>=0 && p<n && p-d<m) { i=p+1; op=1; }
                }
                if (d>=2-e) {
                    int p=prev[d-1].reach;
                    if (p>=0 && p<n && p+1>i) { i=p+1; op=2; }
                }
                if (d<=e-2) {
                    int p=prev[d+1].reach;
                    if (p>i && p-d<=m) { i=p; op=3; }
                }
                if (i<0) { cur[d]={-1,0}; continue; }
                int j=i-d;
                int len=equalRun(q+i,r+j,min(n-i,m-j));
                cur[d]={i+len,4*len+op};
                if (i+len==n && (freeEnd || n-d==m) && abs(d)<abs(endD)) endD=d;
            }
            if (endD>e) continue;
            back.ops.clear();
            int d=endD;
            for (int t=e;t>=0;t--) {
                auto s=cells[t*t+t+d];
                back.push(s.trail>>2,'M');
                switch (s.trail&3) {
                    case 1: back.push(1,'M'); break;
                    case 2: back.push(1,'I'); --d; break;
                    case 3: back.push(1,'D'); ++d; break;
                }
            }
            path.appendReverse(back);
            return {n-endD,e};
        }
        return {-1,0};
    }

    Stats bridge(const char* q,int n,const char* r,int m,bool freeEnd,Runs& path) {
        int pre=equalRun(q,r,min(n,m));
        q+=pre; r+=pre; n-=pre; m-=pre;
        path.push(pre,'M');
        int tail=0;
        if (!freeEnd) {
            while (n && m && q[n-1]==r[m-1]) { --n; --m; ++tail; }
        }
        Stats mid{};
        if (!n || !m) {
            if (freeEnd && !n) m=0;
            path.push(n,'I'); path.push(m,'D');
            mid={m,n+m};
        } else if (n==m && (n==1 || (n>1 && equalRun(q+1,r+1,n-1)>=n-2))) {
            path.push(n,'M');
            mid={m,1+int(n>1 && q[n-1]!=r[m-1])};
        } else {
            constexpr int limit=128;
            mid=wave(q,n,r,m,freeEnd,limit,path);
            if (mid.ref<0) {
                // Bound memory in anchor deserts. Divide near an exact
                // interior word when possible, otherwise at the midpoint.
                if (min(n,m)<48 || max(n,m)>4LL*min(n,m)) {
                    int l=min(n,m),diff=abs(n-m);
                    int mismatches=0;
                    for (int i=0;i<l;i++) mismatches+=q[i]!=r[i];
                    path.push(l,'M');
                    if (n>l) path.push(n-l,'I');
                    if (m>l && !freeEnd) path.push(m-l,'D');
                    mid={freeEnd?l:m,mismatches+(freeEnd && m>l?0:diff)};
                } else {
                    int center=n/2;
                    int split=freeEnd?min(m/2,center):m/2,splitQ=center;
                    int radius=min(384,m/3),best=3*(radius+1);
                    for (int a=max(8,center-32);a<=min(n-9,center+32);a+=4) {
                        int p=split+(a-center);
                        for (int b=max(1,p-radius);b<min(m-8,p+radius+1);b++)
                            if (!memcmp(q+a,r+b,8) && abs(a-center)+abs(b-p)<best) {
                                best=abs(a-center)+abs(b-p); splitQ=a; mid.ref=b;
                            }
                    }
                    if (mid.ref>=0) split=mid.ref;
                    Stats x=bridge(q,splitQ,r,split,false,path);
                    Stats y=bridge(q+splitQ,n-splitQ,r+split,m-split,freeEnd,path);
                    mid={x.ref+y.ref,x.edits+y.edits};
                }
            }
        }
        path.push(tail,'M');
        return {pre+mid.ref+tail,mid.edits};
    }
    Stats prefix(const char* q,int n,const char* r,int m,Runs& result) {
        leftQ.assign(q,n);
        leftR.assign(r,m);
        reverse(leftQ.begin(),leftQ.end());
        reverse(leftR.begin(),leftR.end());
        Runs tmp;
        Stats a=bridge(leftQ.data(),n,leftR.data(),m,true,tmp);
        result.appendReverse(tmp);
        return a;
    }
};
