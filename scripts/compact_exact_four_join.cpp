// Exact XOR-four join with a compact pair index. Hashes ONLY screen:
// distinct full-code collisions are retained and checked without truncation.
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using Clock=std::chrono::steady_clock;
constexpr uint32_t EMPTY=0xffffffffu;
template<class T>void read(std::ifstream& f,T& x){f.read(reinterpret_cast<char*>(&x),sizeof(x));if(!f)throw std::runtime_error("truncated input");}
uint64_t mix(uint64_t x){x+=0x9e3779b97f4a7c15ull;x=(x^(x>>30))*0xbf58476d1ce4e5b9ull;x=(x^(x>>27))*0x94d049bb133111ebull;return x^(x>>31);}

int main(int argc,char** argv){
  try{
    if(argc!=6)throw std::runtime_error("INPUT OUTPUT SECONDS MAX_BYTES HASH_BITS required");
    double seconds=std::stod(argv[3]);uint64_t budget=std::stoull(argv[4]);int bits=std::stoi(argv[5]);
    if(seconds<=0||seconds>90||budget>(1536ull<<20)||bits<1||bits>64)throw std::runtime_error("finite native join budgets required");
    auto started=Clock::now();std::ifstream f(argv[1],std::ios::binary);uint32_t magic,n,chunks;
    read(f,magic);read(f,n);read(f,chunks);
    if(magic!=0x43514a34u||n<4||n>12000||chunks<1||chunks>128)throw std::runtime_error("bounded native four-join header required");
    uint64_t pairs=uint64_t(n)*(n-1)/2,slots=2;while(slots<2*pairs+1)slots*=2;
    uint64_t estimate=12*slots+8*uint64_t(n+1)*chunks+(64ull<<20);
    if(estimate>budget)throw std::runtime_error("native pair-index RAM preallocation guard");
    std::vector<uint64_t> codes(uint64_t(n)*chunks),target(chunks),hash(n);
    for(auto& x:codes)read(f,x);for(auto& x:target)read(f,x);
    if(f.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("trailing native input");
    std::vector<uint64_t> random(chunks*64);for(unsigned i=0;i<random.size();i++)random[i]=mix(i+0x5142554full);
    auto fingerprint=[&](const uint64_t* p){uint64_t h=0;for(unsigned k=0;k<chunks;k++){
      uint64_t x=p[k];while(x){unsigned j=__builtin_ctzll(x);h^=random[64*k+j];x&=x-1;}}
      return bits==64?h:h&((uint64_t(1)<<bits)-1);};
    for(unsigned i=0;i<n;i++)hash[i]=fingerprint(&codes[uint64_t(i)*chunks]);uint64_t wanted=fingerprint(target.data());
    std::unique_ptr<uint64_t[]> keys(new uint64_t[slots]);std::vector<uint32_t> ids(slots,EMPTY);
    std::unordered_map<uint64_t,std::vector<uint32_t>> extras;
    uint64_t trials=0,occupied=0,duplicates=0,collisions=0;std::vector<uint32_t> win;bool complete=true;
    auto equal_pair=[&](uint32_t id,uint32_t i,uint32_t j,bool add_target){
      uint32_t a=id&65535,b=id>>16;for(unsigned k=0;k<chunks;k++)
        if((codes[uint64_t(a)*chunks+k]^codes[uint64_t(b)*chunks+k])!=
           (codes[uint64_t(i)*chunks+k]^codes[uint64_t(j)*chunks+k]^(add_target?target[k]:0)))return false;
      return true;};
    auto address=[&](uint64_t h){uint64_t at=mix(h)&(slots-1);while(ids[at]!=EMPTY&&keys[at]!=h)at=(at+1)&(slots-1);return at;};
    for(uint32_t i=0;i<n&&win.empty()&&complete;i++)for(uint32_t j=i+1;j<n;j++){
      if((trials&4095)==0&&std::chrono::duration<double>(Clock::now()-started).count()>=seconds){complete=false;break;}
      trials++;uint64_t h=hash[i]^hash[j],at=address(wanted^h);uint32_t found=EMPTY;
      if(ids[at]!=EMPTY){if(equal_pair(ids[at],i,j,true))found=ids[at];
        else {auto it=extras.find(wanted^h);if(it!=extras.end())for(auto id:it->second)if(equal_pair(id,i,j,true)){found=id;break;}}}
      if(found!=EMPTY){uint32_t a=found&65535,b=found>>16;
        if(a!=i&&a!=j&&b!=i&&b!=j){win={i,j,a,b};break;}}
      at=address(h);uint32_t id=i|(j<<16);
      if(ids[at]==EMPTY){keys[at]=h;ids[at]=id;occupied++;continue;}
      bool same=equal_pair(ids[at],i,j,false);
      auto it=extras.find(h);if(!same&&it!=extras.end())for(auto old:it->second)if(equal_pair(old,i,j,false)){same=true;break;}
      if(same){duplicates++;continue;}
      if(collisions>=250000)throw std::runtime_error("exact hash-collision storage guard NOT infeasibility");
      extras[h].push_back(id);collisions++;
    }
    std::ofstream out(argv[2]);out<<"{\"status\":\""<<(!win.empty()?"exact_native_four_join_found":complete?"exact_native_four_join_exhausted":"native_four_join_deadline_NOT_infeasibility")
      <<"\",\"indices\":";
    if(win.empty())out<<"null";else{out<<"[";for(unsigned i=0;i<win.size();i++)out<<(i?",":"")<<win[i];out<<"]";}
    out<<",\"complete\":"<<(complete&&win.empty()?"true":"false")<<",\"pairs_tested\":"<<trials
      <<",\"maximum_pairs\":"<<pairs<<",\"pair_index_slots\":"<<slots<<",\"preallocation_estimate_bytes\":"<<estimate
      <<",\"budget_bytes\":"<<budget<<",\"occupied_hash_keys\":"<<occupied<<",\"duplicate_full_codes\":"<<duplicates
      <<",\"retained_distinct_hash_collisions\":"<<collisions<<",\"hash_bits\":"<<bits
      <<",\"seconds\":"<<std::chrono::duration<double>(Clock::now()-started).count()<<"}\n";
    if(!out)throw std::runtime_error("native report write failed");return 0;
  }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 2;}
}
