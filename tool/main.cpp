#include "long.hpp"
#include "short.hpp"

struct Library {
    string tech,left,right;
    Library(const string& line,const string& root) {
        auto a=line.find('\t'), b=line.find('\t',a+1);
        if (a==string::npos||b==string::npos) throw runtime_error("malformed manifest");
        tech=line.substr(a+1,b-a-1);
        auto comma=line.find(',',b+1);
        left=root+line.substr(b+1,comma-b-1);
        if (comma!=string::npos) right=root+line.substr(comma+1);
        if ((tech=="illumina")==right.empty() || (tech!="illumina" && tech!="ont" && tech!="hifi"))
            throw runtime_error("unsupported library");
    }
};
struct Batch {
    vector<Read> reads,mates;
    int n=0,m=0;
    Batch(int size,bool paired):reads(size),mates(paired?size:0) {}
    static int fill(Input& in,vector<Read>& rows,bool paired=true) {
        string tmp;
        int n=0;
        size_t bases=0;
        while (n<int(rows.size()) && (paired || bases<(8U<<20)) && rows[n].get(in,tmp))
            bases+=rows[n++].seq.size();
        return n;
    }
};
void process(const Index& idx,const Library& lib,int threads,ostream& sam) {
    bool paired=lib.tech=="illumina";
    int size=paired?16384:512;
    Input left(lib.left);
    unique_ptr<Input> right(paired?new Input(lib.right):nullptr);
    Batch current(size,paired),next(size,paired);
    vector<string> lines(size);
    vector<LongMapper> work(threads,LongMapper(idx,lib.tech=="hifi"));
    vector<ShortMapper> both(threads,ShortMapper(idx));
    Insert model;
    evidence::Pool pool(size);
    #pragma omp parallel sections num_threads(min(threads,2))
    {
        #pragma omp section
        current.n=Batch::fill(left,current.reads,paired);
        #pragma omp section
        if (right) current.m=Batch::fill(*right,current.mates);
    }
    if (paired) {
        if (current.m!=current.n) throw runtime_error("unequal mate counts");
        vector<int> lens(min(current.n,4096));
        #pragma omp parallel for num_threads(threads)
        for (int i=0;i<int(lens.size());i++)
            lens[i]=both[omp_get_thread_num()].sample(current.reads[i],current.mates[i]);
        lens.erase(remove(lens.begin(),lens.end(),-1),lens.end());
        model.fit(lens);
    }
    // Readers rejoin the dynamic work queue as soon as their portion
    // of the next batch is ready. SAM buffers stay indexed by input order.
    int grain=paired?8:1;
    while (current.n) {
        #pragma omp parallel num_threads(threads)
        {
            int worker=omp_get_thread_num();
            if (!worker) next.n=Batch::fill(left,next.reads,paired);
            if (right && worker==min(omp_get_num_threads()-1,1)) next.m=Batch::fill(*right,next.mates);
            #pragma omp for schedule(dynamic,grain)
            for (int i=0;i<current.n;i++) {
                lines[i].clear();
                if (paired) both[worker].map(current.reads[i],current.mates[i],model,lines[i],pool.batch[i]);
                else work[worker].map(current.reads[i],lines[i]);
            }
        }
        if (paired && next.m!=next.n) throw runtime_error("unequal mate counts");
        for (int i=0;i<current.n;i++) sam<<lines[i];
        if (paired) {
            pool.merge(current.n);
            for (auto& lane:both) {
                auto& v=lane.observations;
                pool.observations.insert(pool.observations.end(),v.begin(),v.end());
                v.clear();
                auto& spans=lane.spans;
                pool.spans.insert(pool.spans.end(),spans.begin(),spans.end());
                spans.clear();
            }
            if (pool.full() || !next.n) pool.finish(idx.ref,threads,sam);
        }
        swap(current,next);
    }
}
int main(int argc,char** argv) try {
    if (argc!=5) throw runtime_error("usage: run.sh ref.fa manifest.tsv out.sam threads");
    int threads=max(1,stoi(argv[4]));
    omp_set_dynamic(0);
    omp_set_num_threads(threads);
    Reference ref(argv[1]);
    string file=argv[2],line,root=file.substr(0,file.rfind('/')+1);
    ifstream manifest(file);
    if (!getline(manifest,line)) throw runtime_error("missing manifest");
    ofstream sam(argv[3]);
    sam.exceptions(ios::failbit|ios::badbit);
    sam<<"@HD\tVN:1.6\tSO:unsorted\n";
    for (auto& c:ref.ctg) sam<<"@SQ\tSN:"<<c.name<<"\tLN:"<<c.hi-c.lo<<"\n";
    string current;
    unique_ptr<Index> index;
    while (getline(manifest,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        if (line.empty()) continue;
        Library lib(line,root);
        if (lib.tech!=current) {
            current=lib.tech;
            bool big=ref.seq.size()>200000000;
            Seeds param=current=="illumina"? (big?Seeds{17,7}:Seeds{15,8}):
                        current=="hifi"?Seeds{19,18}:(big?Seeds{15,9}:Seeds{13,8});
            index.reset();
            index=make_unique<Index>(ref,param,threads);
        }
        process(*index,lib,threads,sam);
    }
    sam.close();
    return 0;
} catch (const exception& e) {
    cerr<<"WeftRoute: "<<e.what()<<"\n"; return 1;
}
