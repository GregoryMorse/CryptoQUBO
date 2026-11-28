// Bounded exact four-cell exchange. Hashes screen; full 256-bit codes decide.
// Equal hash keys with distinct full codes are retained, never silently lost.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#include <omp.h>

using Code = std::array<uint64_t,8>;
using Clock = std::chrono::steady_clock;
static constexpr uint32_t EMPTY = 0xffffffffu;

struct Cell { Code q; uint32_t cost; uint64_t h; };
static uint64_t rol(uint64_t x,int n) { return (x<<n)|(x>>(64-n)); }
static uint64_t fingerprint(const Code& q,int bits) {
    uint64_t h=q[0]^rol(q[1],13)^rol(q[2],29)^rol(q[3],47);
    for(int j=4;j<8;j++)h^=rol(q[j],(13*j)%64);
    return bits==64?h:h&((uint64_t(1)<<bits)-1);
}
static uint64_t mix(uint64_t x) {
    x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;
    return x^(x>>31);
}
static Code sum(const Code&a,const Code&b) {
    Code out;for(int k=0;k<8;k++)out[k]=a[k]^b[k];return out;
}
static uint32_t pack(uint32_t a,uint32_t b) { return a|(b<<16); }

struct PairIndex {
    const std::vector<Cell>& cells;
    size_t size,mask,occupied=0,duplicate_codes=0,distinct_hash_collisions=0;
    std::unique_ptr<uint64_t[]> keys;
    std::vector<uint32_t> ids;
    std::unordered_map<uint64_t,std::vector<uint32_t>> extras;
    PairIndex(const std::vector<Cell>& c,uint64_t maximum):cells(c) {
        size=2;while(size<maximum*2+1)size*=2;
        if(size>(uint64_t(1)<<28))throw std::runtime_error("finite pair-index RAM guard");
        mask=size-1;keys.reset(new uint64_t[size]);ids.assign(size,EMPTY);
    }
    Code code(uint32_t id) const {return sum(cells[id&65535].q,cells[id>>16].q);}
    void insert(uint32_t a,uint32_t b) {
        uint64_t h=cells[a].h^cells[b].h;uint32_t id=pack(a,b);size_t at=mix(h)&mask;
        while(ids[at]!=EMPTY&&keys[at]!=h)at=(at+1)&mask;
        if(ids[at]==EMPTY) {keys[at]=h;ids[at]=id;occupied++;return;}
        Code q=code(id);
        if(q==code(ids[at])) {duplicate_codes++;return;}
        auto& more=extras[h];
        for(auto old:more)if(q==code(old)){duplicate_codes++;return;}
        more.push_back(id);distinct_hash_collisions++;
    }
    bool lookup(uint64_t h,const Code& wanted,uint32_t& id) const {
        size_t at=mix(h)&mask;
        while(ids[at]!=EMPTY&&keys[at]!=h)at=(at+1)&mask;
        if(ids[at]==EMPTY)return false;
        if(code(ids[at])==wanted){id=ids[at];return true;}
        auto p=extras.find(h);
        if(p!=extras.end())for(auto other:p->second)if(code(other)==wanted){id=other;return true;}
        return false;
    }
};

struct Target {Code q;uint32_t mask;uint32_t count;uint64_t h;};
struct Trace {std::string pattern;uint64_t eligible=0,queries=0;bool complete=false;std::vector<uint8_t> completed_rows;};
template<class T>static void read(std::ifstream& f,T& x) {
    f.read(reinterpret_cast<char*>(&x),sizeof(x));if(!f)throw std::runtime_error("truncated binary input");
}

// Conditional cells cost one ONLY if their controller is among retained states.
static int conditional_join(int argc,char**argv) {
    auto started=Clock::now();double seconds=std::stod(argv[3]);int threads=std::stoi(argv[4]);int bits=std::stoi(argv[6]);
    if(seconds<1||seconds>600||threads<1||threads>4||bits<1||bits>64)throw std::runtime_error("bounded conditional settings required");
    omp_set_num_threads(threads);auto expired=[&](){return std::chrono::duration<double>(Clock::now()-started).count()>=seconds;};
    std::ifstream f(argv[1],std::ios::binary);uint32_t magic,n,oldn,chunks=4;read(f,magic);read(f,n);read(f,oldn);
    if(magic==0x51424a44u)read(f,chunks);
    if((magic!=0x51424a43u&&magic!=0x51424a44u)||chunks<1||chunks>8||n>6000000||oldn<5||oldn>12)throw std::runtime_error("finite conditional header required");
    std::vector<Cell> cells(n);
    for(auto&c:cells){for(unsigned j=0;j<chunks;j++)read(f,c.q[j]);read(f,c.cost);if(c.cost>oldn)throw std::runtime_error("invalid controller");c.h=fingerprint(c.q,bits);}
    std::vector<Code> old(oldn);for(auto&q:old)for(unsigned j=0;j<chunks;j++)read(f,q[j]);
    if(f.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("conditional input trailing bytes");
    size_t slots=2;while(slots<uint64_t(n)*2+1)slots*=2;
    std::unique_ptr<uint64_t[]> keys(new uint64_t[slots]);std::vector<uint32_t> head(slots,EMPTY),next(n,EMPTY);
    size_t hashkeys=0,shared=0;
    for(uint32_t i=0;i<n;i++) {
        size_t at=mix(cells[i].h)&(slots-1);while(head[at]!=EMPTY&&keys[at]!=cells[i].h)at=(at+1)&(slots-1);
        if(head[at]==EMPTY){keys[at]=cells[i].h;hashkeys++;}else shared++;
        next[i]=head[at];head[at]=i;
    }
    auto lookup=[&](uint64_t h,const Code&wanted,uint32_t allowed,uint32_t&id) {
        size_t at=mix(h)&(slots-1);while(head[at]!=EMPTY&&keys[at]!=h)at=(at+1)&(slots-1);
        if(head[at]==EMPTY)return false;
        for(uint32_t i=head[at];i!=EMPTY;i=next[i])if((cells[i].cost==oldn||(allowed>>cells[i].cost&1))&&cells[i].q==wanted){id=i;return true;}
        return false;
    };
    std::atomic<bool>found(false),timed(false);uint32_t winmask=0;std::vector<uint32_t> win;
    uint64_t singles=0,pairqueries=0;std::vector<uint32_t> completed;
    for(unsigned removed=2;removed<=oldn&&!found&&!timed;removed++)for(uint32_t mask=1;mask<(1u<<oldn)&&!found&&!timed;mask++) {
        if(__builtin_popcount(mask)!=removed)continue;
        Code target={0,0,0,0};for(unsigned j=0;j<oldn;j++)if(mask>>j&1)target=sum(target,old[j]);
        uint32_t allowed=((1u<<oldn)-1)^mask,id;uint64_t h=fingerprint(target,bits);singles++;
        if(lookup(h,target,allowed,id)){winmask=mask;win={id};found=true;break;}
        if(removed<3)continue;
        uint64_t count=0;
        #pragma omp parallel for schedule(dynamic,4096) reduction(+:count)
        for(uint32_t i=0;i<n;i++) {
            if(found||timed)continue;
            if((i&4095)==0&&expired()){timed=true;continue;}
            if(cells[i].cost!=oldn&&!(allowed>>cells[i].cost&1))continue;
            uint32_t other;count++;
            if(lookup(h^cells[i].h,sum(target,cells[i].q),allowed,other)) {
                #pragma omp critical
                {if(!found){winmask=mask;win={i,other};found=true;}}
            }
        }
        pairqueries+=count;if(!found&&!timed)completed.push_back(mask);
    }
    std::ofstream out(argv[2]);out<<"{\"format\":\"cryptoqubo.conditional-fanout-join.v1\",\"found\":"<<(found?"true":"false")
       <<",\"complete\":"<<(!found&&!timed?"true":"false")<<",\"functions\":"<<n<<",\"hash_keys\":"<<hashkeys<<",\"shared_hash_entries\":"<<shared
       <<",\"single_queries\":"<<singles<<",\"pair_queries\":"<<pairqueries<<",\"target_old_mask\":"<<winmask<<",\"new_indices\":[";
    for(size_t i=0;i<win.size();i++)out<<(i?",":"")<<win[i];out<<"],\"completed_pair_target_masks\":[";
    for(size_t i=0;i<completed.size();i++)out<<(i?",":"")<<completed[i];
    out<<"],\"seconds\":"<<std::chrono::duration<double>(Clock::now()-started).count()<<"}\n";
    if(!out)throw std::runtime_error("conditional result write failed");return 0;
}

int main(int argc,char**argv) {
    if(argc!=8) {std::cerr<<"INPUT OUTPUT SECONDS THREADS MODE HASHBITS RESUME\n";return 2;}
    try {
        if(std::string(argv[5])=="conditional")return conditional_join(argc,argv);
        auto started=Clock::now();double seconds=std::stod(argv[3]);int threads=std::stoi(argv[4]);
        std::string mode=argv[5];int hashbits=std::stoi(argv[6]);
        if(seconds<1||seconds>600||threads<1||threads>4||hashbits<1||hashbits>64||
                (mode!="scalar-pairs"&&mode!="counter-pairs"))throw std::runtime_error("bounded explicit settings required");
        omp_set_num_threads(threads);
        auto expired=[&](){return std::chrono::duration<double>(Clock::now()-started).count()>=seconds;};
        std::ifstream f(argv[1],std::ios::binary);uint32_t magic,n,oldn;read(f,magic);read(f,n);read(f,oldn);
        if(magic!=0x51424a34u||n>60000||oldn<5||oldn>12)throw std::runtime_error("invalid finite bank header");
        std::vector<Cell> cells(n);std::vector<uint32_t> old(oldn),scalar,counter;
        for(auto&c:cells){for(int j=0;j<4;j++)read(f,c.q[j]);read(f,c.cost);c.h=fingerprint(c.q,hashbits);
            if(c.cost>2)throw std::runtime_error("invalid technology cost");}
        for(auto&i:old){read(f,i);if(i>=n||cells[i].cost!=1)throw std::runtime_error("invalid seed index");}
        if(f.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("trailing binary input");
        for(uint32_t i=0;i<n;i++) {if(cells[i].cost==1)scalar.push_back(i);if(cells[i].cost==2)counter.push_back(i);}
        std::unordered_map<std::string,std::vector<uint8_t>> skipped;
        if(std::string(argv[7])!="-") {
            std::ifstream saved(argv[7],std::ios::binary);uint32_t count;read(saved,count);
            if(count>4)throw std::runtime_error("invalid resume pattern count");
            for(uint32_t j=0;j<count;j++) {
                uint32_t pattern,length;read(saved,pattern);read(saved,length);
                if(pattern!=1111&&pattern!=1112&&pattern!=1122&&pattern!=1222)throw std::runtime_error("invalid resume pattern");
                if(length!=(pattern==1122?counter.size():scalar.size()))throw std::runtime_error("resume row count differs");
                std::vector<uint8_t> flags(length);for(auto&v:flags){read(saved,v);if(v>1)throw std::runtime_error("nonBoolean resume flag");}
                skipped.emplace(std::to_string(pattern),std::move(flags));
            }
            if(saved.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("trailing resume bytes");
        }
        std::vector<Target> targets;
        for(uint32_t mask=1;mask<(uint32_t(1)<<oldn);mask++) {
            unsigned count=__builtin_popcount(mask);if(count<5)continue;
            Code q={0,0,0,0};for(unsigned j=0;j<oldn;j++)if(mask>>j&1)q=sum(q,cells[old[j]].q);
            targets.push_back({q,mask,count,fingerprint(q,hashbits)});
        }
        const auto& stored=mode=="scalar-pairs"?scalar:counter;
        uint64_t pair_count=uint64_t(stored.size())*(stored.size()-1)/2;
        PairIndex index(cells,pair_count);bool build_complete=true;
        for(size_t i=0;i<stored.size();i++) {
            if(expired()){build_complete=false;break;}
            for(size_t j=i+1;j<stored.size();j++)index.insert(stored[i],stored[j]);
        }
        std::cout<<"index ready: "<<index.occupied<<" hash keys,"<<index.duplicate_codes
                 <<" exact duplicates,"<<index.distinct_hash_collisions<<" retained distinct collisions\n"<<std::flush;
        std::atomic<bool> found(false),timed(false);uint32_t winmask=0;std::array<uint32_t,4> win={};
        std::vector<Trace> traces;
        auto query=[&](const std::vector<uint32_t>&left,const std::vector<uint32_t>&right,
                       bool same,unsigned charge,std::string name) {
            Trace tr;tr.pattern=name;
            tr.completed_rows.assign(left.size(),0);
            auto saved=skipped.find(name);
            std::vector<Target> eligible;for(auto&t:targets)if(t.count>charge)eligible.push_back(t);
            tr.eligible=eligible.size();uint64_t total=0;
            if(!build_complete||found||timed){traces.push_back(tr);return;}
            #pragma omp parallel for schedule(dynamic,1) reduction(+:total)
            for(size_t i=0;i<left.size();i++) {
                if(saved!=skipped.end()&&saved->second[i]){tr.completed_rows[i]=1;continue;}
                if(found||timed)continue;
                if(expired()){timed=true;continue;}
                for(size_t j=same?i+1:0;j<right.size();j++) {
                    if(found||timed)break;
                    uint32_t a=left[i],b=right[j];uint64_t h=cells[a].h^cells[b].h;
                    Code pair=sum(cells[a].q,cells[b].q);
                    for(const auto&t:eligible) {
                        uint64_t other=h^t.h;
                        // Same pair family: examine at least one of the two orders.
                        if(name=="1111"&&h>other)continue;
                        total++;uint32_t id;
                        if(!index.lookup(other,sum(pair,t.q),id))continue;
                        #pragma omp critical
                        {if(!found){winmask=t.mask;win={a,b,id&65535,id>>16};found=true;}}
                        break;
                    }
                }
                if(!found&&!timed)tr.completed_rows[i]=1;
            }
            tr.queries=total;tr.complete=!found&&!timed;traces.push_back(tr);
            std::cout<<"pattern "<<name<<": "<<total<<" exact-screened queries, complete="<<tr.complete<<"\n"<<std::flush;
        };
        if(mode=="scalar-pairs") {
            query(scalar,scalar,true,4,"1111");
            query(scalar,counter,false,5,"1112");
            query(counter,counter,true,6,"1122");
        }else query(scalar,counter,false,7,"1222");
        bool complete=build_complete&&!found&&!timed;
        std::ofstream out(argv[2]);
        out<<"{\n\"format\":\"cryptoqubo.native-four-cell-join.v1\",\n\"found\":"<<(found?"true":"false")
           <<",\n\"complete\":"<<(complete?"true":"false")<<",\n\"build_complete\":"<<(build_complete?"true":"false")
           <<",\n\"mode\":\""<<mode<<"\",\n\"hash_bits\":"<<hashbits
           <<",\n\"pair_index_slots\":"<<index.size<<",\n\"pair_index_array_bytes\":"<<index.size*12
           <<",\n\"unique_pair_hashes\":"<<index.occupied<<",\n\"duplicate_full_codes\":"<<index.duplicate_codes
           <<",\n\"distinct_full_code_hash_collisions_retained\":"<<index.distinct_hash_collisions
           <<",\n\"target_old_mask\":"<<winmask<<",\n\"new_indices\":[";
        if(found)for(int j=0;j<4;j++)out<<(j?",":"")<<win[j];
        out<<"],\n\"traces\":[";
        for(size_t i=0;i<traces.size();i++) {
            auto&t=traces[i];out<<(i?",":"")<<"{\"pattern\":\""<<t.pattern<<"\",\"eligible_old_subsets\":"<<t.eligible
                <<",\"exact_screened_queries\":"<<t.queries<<",\"complete\":"<<(t.complete?"true":"false")<<",\"completed_outer_rows\":[";
            bool first=true;for(size_t j=0;j<t.completed_rows.size();j++)if(t.completed_rows[j]){out<<(first?"":",")<<j;first=false;}
            out<<"]}";
        }
        out<<"],\n\"seconds\":"<<std::chrono::duration<double>(Clock::now()-started).count()<<"\n}\n";
        if(!out)throw std::runtime_error("output write failed");
        return 0;
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
