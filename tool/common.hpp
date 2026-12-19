#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

using namespace std;
using U64 = uint64_t;
using I64 = int64_t;
using U32 = uint32_t;
using Byte = unsigned char;

// The toolchain ships the zlib runtime. Only its public file I/O ABI is needed.
extern "C" {
    struct gzFile_s;
    gzFile_s* gzopen(const char*, const char*);
    int gzbuffer(gzFile_s*, unsigned);
    int gzread(gzFile_s*, void*, unsigned);
    int gzclose(gzFile_s*);
}

struct Input {
    static const int block = 1 << 18;
    gzFile_s *file;
    unique_ptr<char[]> buf{new char[block]};
    int pos=0, end=0;
    explicit Input(const string& path) : file(gzopen(path.c_str(),"rb")) {
        if (!file) throw runtime_error("cannot open "+path);
        gzbuffer(file,block);
    }
    ~Input() { gzclose(file); }
    bool line(string& s) {
        s.clear();
        do {
            if (pos==end) {
                end=gzread(file,buf.get(),block);
                if (end<0) throw runtime_error("input read error");
                pos=0;
                if (!end) return !s.empty();
            }
            char *b=buf.get()+pos;
            char *e=(char*)memchr(b,'\n',end-pos);
            if (e) {
                s.append(b,e-b);
                pos=int(e-buf.get())+1;
                if (!s.empty() && s.back()=='\r') s.pop_back();
                return true;
            }
            s.append(b,end-pos);
            pos=end;
        } while (true);
    }
};

struct Tables {
    Byte bases[256];
    char complement[256];
    Tables() {
        memset(bases,4,sizeof(bases));
        memset(complement,'N',sizeof(complement));
        const string alpha="ACGTRYMKBDHVNSW", rev="TGCAYRKMVHDBNSW";
        for (size_t i=0;i<alpha.size();i++) {
            Byte c=alpha[i];
            if (i<4) bases[c]=i;
            complement[c]=rev[i];
        }
    }
};
inline const Tables dna;
inline void upper(string& s) { for (char& c:s) c &= ~32; }
inline void revcomp(const string& s,string& out) {
    out.resize(s.size());
    for (size_t i=0;i<s.size();i++) out[s.size()-1-i]=dna.complement[Byte(s[i])];
}
struct Read {
    string name, seq, qual;
    bool get(Input& file, string& tmp) {
        if (!file.line(tmp)) return false;
        if (tmp.empty() || tmp[0]!='@') throw runtime_error("expected FASTQ name");
        size_t n=1;
        while (n<tmp.size() && tmp[n]>' ') ++n;
        if (n>3 && tmp[n-2]=='/' && (tmp[n-1]=='1'||tmp[n-1]=='2')) n-=2;
        name.assign(tmp,1,n-1);
        if (!file.line(seq)||!file.line(tmp)||!file.line(qual)||seq.size()!=qual.size())
            throw runtime_error("bad FASTQ record");
        upper(seq);
        return true;
    }
};
struct Contig { string name; I64 lo, hi; };
struct Reference {
    vector<Contig> ctg;
    string seq;
    vector<int> page;
    explicit Reference(const string& path) {
        Input data(path);
        string line;
        ifstream in(path,ios::binary|ios::ate);
        auto size=in.tellg();
        if (size>0) seq.reserve(size);
        while (data.line(line)) {
            if (line.empty()) continue;
            if (line.front()=='>') {
                auto b=line.find_first_not_of(" \t",1);
                seq+='N';
                ctg.push_back({line.substr(b,line.find_first_of(" \t",b)-b),I64(seq.size()),I64(seq.size())});
            } else {
                if (ctg.empty()) throw runtime_error("no contig name");
                while (!line.empty() && line.back()<=' ') line.pop_back();
                upper(line); seq+=line; ctg.back().hi=seq.size();
            }
        }
        if (ctg.empty()||seq.size()>=(1ULL<<33)) throw runtime_error("reference size unsupported");
        int id=0;
        for (I64 x=0;x<I64(seq.size());x+=4096) {
            while (ctg[id].hi<=x && id+1<int(ctg.size())) ++id;
            page.push_back(id);
        }
    }
    int locate(I64 x) const {
        int id=page[x>>12];
        while (ctg[id].hi<=x && id+1<int(ctg.size())) ++id;
        return id;
    }
};
struct Alignment {
    int id=-1;
    I64 start=0,end=0;
    bool rev=false;
    int mapq=0;
    string cigar;
    bool mapped() const { return id>=0; }
};
inline void appendNum(string& out,I64 x) {
    if (x<0) { x=-x; out+='-'; }
    char tmp[24]; char* p=tmp+sizeof(tmp);
    do { *--p=char('0'+x%10); x/=10; } while (x);
    out.append(p,tmp+sizeof(tmp)-p);
}
inline void emit(string &dst,const Reference& ref,const Read& r,const Alignment& a,
                 const Alignment *mate=nullptr,int number=0,bool proper=false) {
    int flag=(a.mapped()?0:4)|(a.rev?16:0);
    I64 tlen=0;
    if (mate) {
        flag|=1|number|(proper?2:0)|(mate->mapped()?0:8)|(mate->rev?32:0);
        if (a.mapped() && mate->id==a.id) {
            tlen=max(a.end,mate->end)-min(a.start,mate->start);
            if (mate->start<a.start || (mate->start==a.start && number==128)) tlen=-tlen;
        }
    }
    dst+=r.name; dst+='\t'; appendNum(dst,flag); dst+='\t';
    if (a.mapped()) {
        dst+=ref.ctg[a.id].name; dst+='\t'; appendNum(dst,a.start+1-ref.ctg[a.id].lo);
        dst+='\t'; appendNum(dst,a.mapq); dst+='\t'; dst+=a.cigar;
    } else dst+="*\t0\t0\t*";
    if (mate && mate->mapped()) {
        dst+='\t';
        if (a.id==mate->id) dst+='=';
        else dst+=ref.ctg[mate->id].name;
        dst+='\t'; appendNum(dst,mate->start+1-ref.ctg[mate->id].lo);
        dst+='\t'; appendNum(dst,tlen); dst+='\t';
    } else dst+="\t*\t0\t0\t";
    if (a.rev) {
        size_t j=dst.size(); dst.resize(j+r.seq.size());
        for (size_t i=0;i<r.seq.size();i++)
            dst[j+i]=dna.complement[Byte(r.seq[r.seq.size()-1-i])];
        dst+='\t'; dst.append(r.qual.rbegin(),r.qual.rend());
    } else {
        dst+=r.seq; dst+='\t'; dst+=r.qual;
    }
    dst+='\n';
}
