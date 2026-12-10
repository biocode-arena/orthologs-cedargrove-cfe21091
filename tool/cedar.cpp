#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
static const string alphabet="ARNDCQEGHILKMFPSTWYVX";
static const int8_t mat[21][21]={
{4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0,0},
{-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3,0},
{-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3,0},
{-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3,0},
{0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,0},
{-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2,0},
{-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2,0},
{0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3,0},
{-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3,0},
{-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3,0},
{-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1,0},
{-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2,0},
{-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1,0},
{-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1,0},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2,0},
{1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2,0},
{0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0,0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3,0},
{-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1,0},
{0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4,0},
{0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0}};
int enc[256], red[21];
struct Protein{string id;vector<uint8_t> s;int sp;float self=0;};
vector<Protein> prot; int species=0;
vector<int> representatives;vector<vector<int>> copies;
double opt(const char* k,double d){const char* v=getenv(k);return v?atof(v):d;}
void readtar(const string& file){
 ifstream in(file,ios::binary);if(!in)throw runtime_error("Cannot read archive");array<char,512> h;
 while(in.read(h.data(),512)){
  if(!h[0])break;
  uint64_t len=0;for(int j=124;j<136;j++)if(h[j]>='0'&&h[j]<='7')len=len*8+h[j]-'0';
  char type=h[156];
  // Every regular archive member is a genome under the input contract.
  // Do not depend on the short tar name field: long names can use PAX/GNU headers.
  if(type=='0'||type==0){
   string data(len,'\0');if(!in.read(data.data(),len))throw runtime_error("Truncated archive");int cur=-1;
   istringstream f(data);string line;
   while(getline(f,line)){
    if(!line.empty()&&line[0]=='>'){
     istringstream header(line.substr(1));string id;header>>id;
     if(id.empty())throw runtime_error("Empty FASTA identifier");
     prot.push_back({id,{},species,0});cur=prot.size()-1;
    }else if(cur>=0){for(unsigned char c:line)if(isalpha(c)){int a=enc[toupper(c)];prot[cur].s.push_back(a);prot[cur].self+=mat[a][a];}}
   }species++;
  }else in.seekg(len,ios::cur);
  in.seekg((512-len%512)%512,ios::cur);
 }
}
uint64_t mix(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}

struct SKey{uint32_t key;int pos;};
static const uint32_t exact_space=21*21*21*21;
static const uint32_t reduced_space=9*9*9*9*9*9;
static const uint32_t key_space=exact_space+reduced_space;
vector<SKey> seeds(const Protein& p,int mode){
 vector<SKey> out;const auto& s=p.s;int k=mode==0?4:6;int base=mode==0?21:9;
 uint32_t modulus=1;for(int j=1;j<k;j++)modulus*=base;
 uint32_t val=0;
 for(int j=0;j<(int)s.size();j++){
  val=(val%modulus)*base+(mode==0?s[j]:red[s[j]]);
  if(j>=k-1){
   int pos=j-k+1;int counts[21]={};int maxc=0,distinct=0;for(int z=pos;z<=j;z++){int c=mode==0?s[z]:red[s[z]];if(!counts[c]++)distinct++;maxc=max(maxc,counts[c]);}
   if(distinct>=3&&maxc<=k-2)out.push_back({val+(mode?exact_space:0),pos});
  }
 }
 return out;
}
vector<SKey> allseeds(const Protein& p,int limit){
 auto a=seeds(p,0),b=seeds(p,1);a.insert(a.end(),b.begin(),b.end());
 sort(a.begin(),a.end(),[](auto a,auto b){return a.key!=b.key?a.key<b.key:a.pos<b.pos;});
 size_t out=0;
 for(size_t i=0;i<a.size();){size_t j=i+1;while(j<a.size()&&a[j].key==a[i].key)j++;a[out++]=a[i];if(j-i>1)a[out++]=a[j-1];i=j;}
 a.resize(out);
 if((int)a.size()>limit){
  nth_element(a.begin(),a.begin()+limit,a.end(),[](auto a,auto b){uint64_t x=mix(a.key),y=mix(b.key);return x!=y?x<y:a.pos<b.pos;});a.resize(limit);
 }
 return a;
}
struct Hit{int a,b,score,aln,ident;float norm,cova,covb;};
struct Align{int score=0,alen=0,ident=0,ai=0,bi=0,ae=0,be=0;};
Align bandalign(const Protein& a,const Protein& b,int diag,int band){
 int n=a.s.size(),m=b.s.size();
 vector<int> prev(m+1),cur(m+1),vert(m+1,-100000);
 // Two gap-extension bits and a direction suffice for traceback within the band.
 int W=2*band+3;
 vector<uint8_t> trace((size_t)(n+1)*W,0);
 int best=0,endi=0,endj=0;
 for(int i=1;i<=n;i++){
  int lo=max(1,i-diag-band),hi=min(m,i-diag+band),hor=-100000;
  if(lo>hi)continue;
  cur[lo-1]=0;
  for(int j=lo;j<=hi;j++){
   int v=prev[j]-11;int ve=vert[j]-1;bool vex=ve>v;vert[j]=max(v,ve);
   int h=cur[j-1]-11;int he=hor-1;bool hex=he>h;hor=max(h,he);
   int vdiag=prev[j-1]+mat[a.s[i-1]][b.s[j-1]];
   int x=max(0,max(vdiag,max(vert[j],hor)));
   uint8_t tr=0;if(x>0){if(x==vdiag)tr=1;else if(x==vert[j])tr=2;else tr=3;}
   if(vex)tr|=4;
   if(hex)tr|=8;
   cur[j]=x;trace[(size_t)i*W+(j-(i-diag-band)+1)]=tr;
   if(x>best){best=x;endi=i;endj=j;}
  }
  if(hi<m)cur[hi+1]=0;
  // Reset vertical states which are about to enter at the right boundary.
  if(hi<m)vert[hi+1]=-100000;
  swap(prev,cur);
 }
 Align r;r.score=best;r.ae=endi;r.be=endj;int i=endi,j=endj,state=0;
 while(i>0&&j>0){
  int ix=j-(i-diag-band)+1;if(ix<0||ix>=W)break;uint8_t tr=trace[(size_t)i*W+ix];
  int t=state?state:(tr&3);if(!t)break;
  r.alen++;
  if(t==1){r.ident+=(a.s[i-1]==b.s[j-1]);i--;j--;state=0;}
  else if(t==2){i--;state=(tr&4)?2:0;}
  else{j--;state=(tr&8)?3:0;}
 }
 r.ai=i;r.bi=j;return r;
}

Align ungapped_alignment(const Protein& a,const Protein& b,int diag){
 int start=max(0,diag),end=min((int)a.s.size(),(int)b.s.size()+diag);
 int run=0,best=0,begin=start,best_begin=start,best_end=start;
 for(int x=start;x<end;x++){
  run+=mat[a.s[x]][b.s[x-diag]];
  if(run<=0){run=0;begin=x+1;}
  if(run>best){best=run;best_begin=begin;best_end=x+1;}
 }
 Align r;r.score=best;r.ai=best_begin;r.ae=best_end;r.bi=best_begin-diag;r.be=best_end-diag;r.alen=best_end-best_begin;
 for(int x=best_begin;x<best_end;x++)r.ident+=(a.s[x]==b.s[x-diag]);
 return r;
}
void collapse_identical(){
 unordered_map<uint64_t,vector<int>> seen;copies.resize(prot.size());
 for(int i=0;i<(int)prot.size();i++){
  uint64_t h=1469598103934665603ULL;for(auto a:prot[i].s){h^=a+1;h*=1099511628211ULL;}
  auto& v=seen[h];int rep=-1;for(int j:v)if(prot[i].self>0&&prot[i].s==prot[j].s){rep=j;break;}
  if(rep<0){v.push_back(i);rep=i;representatives.push_back(i);}copies[rep].push_back(i);
 }
 cerr<<"Distinct sequences: "<<representatives.size()<<"\n";
}

struct Anchor{int diag,pos;};
int anchored_ungap(const Protein& a,const Protein& b,int diag,int pos){
 int n=a.s.size(),m=b.s.size(),sum=0,left=0,right=0;
 int start=max(0,diag),end=min(n,m+diag);pos=max(start,min(end,pos));
 for(int x=pos-1;x>=start;x--){sum+=mat[a.s[x]][b.s[x-diag]];left=max(left,sum);if(left-sum>20)break;}
 sum=0;for(int x=pos;x<end;x++){sum+=mat[a.s[x]][b.s[x-diag]];right=max(right,sum);if(right-sum>20)break;}
 return left+right;
}
struct Cand{int p;float v;};
struct SearchJob{int a,b,diag,band,ungap;};
struct PairJob{int a,b,diag,band,diag2,band2;};
vector<Hit> search(int threads){
 int n=prot.size();collapse_identical();int unique=representatives.size();int limit=opt("CEDAR_SEEDS",unique>20000?256:100000);
 int maxpost=opt("CEDAR_POST",unique>20000?256:1200);
 vector<uint32_t> offsets(key_space+1,0),frequency(key_space,0);

 int index_threads=max(1,min(threads,(int)opt("CEDAR_INDEX_THREADS",unique<5000?1:threads)));
 vector<vector<uint32_t>> local_counts(index_threads,vector<uint32_t>(key_space,0));
 vector<thread> builders;
 for(int t=0;t<index_threads;t++)builders.emplace_back([&,t]{
  auto& counts=local_counts[t];
  for(int z=t;z<unique;z+=index_threads){int i=representatives[z];auto a=allseeds(prot[i],limit);for(auto x:a)counts[x.key]++;}
 });
 for(auto& t:builders)t.join();
 builders.clear();
 for(uint32_t k=0;k<key_space;k++){
  uint64_t total=offsets[k];for(auto& v:local_counts)total+=v[k];
  if(total>UINT32_MAX)throw runtime_error("Index exceeds 32-bit posting limit");
  offsets[k+1]=total;
 }
 vector<uint64_t> postings(offsets.back());
 for(uint32_t k=0;k<key_space;k++){uint32_t cursor=offsets[k];for(auto& v:local_counts){uint32_t count=v[k];v[k]=cursor;cursor+=count;}}
 for(int t=0;t<index_threads;t++)builders.emplace_back([&,t]{
  auto& cursor=local_counts[t];
  for(int z=t;z<unique;z+=index_threads){int i=representatives[z];auto a=allseeds(prot[i],limit);for(auto x:a)postings[cursor[x.key]++]=(uint64_t(i)<<32)|uint32_t(x.pos);}
 });
 for(auto& t:builders)t.join();
 vector<vector<uint32_t>>().swap(local_counts);
 uint32_t write=0;
 for(uint32_t k=0;k<key_space;k++){
  uint32_t begin=offsets[k],end=offsets[k+1];frequency[k]=end-begin;offsets[k]=write;
  if(end-begin>(uint32_t)maxpost){
   // Sample frequent words instead of dropping them. A word-specific
   // ordering gives every sequence a chance to remain discoverable.
   nth_element(postings.begin()+begin,postings.begin()+begin+maxpost,postings.begin()+end,[k](uint64_t a,uint64_t b){uint64_t x=mix((a&0xffffffff00000000ULL)^k),y=mix((b&0xffffffff00000000ULL)^k);return x!=y?x<y:a<b;});end=begin+maxpost;
  }
  for(uint32_t j=begin;j<end;j++)postings[write++]=postings[j];
 }
 offsets[key_space]=write;postings.resize(write);postings.shrink_to_fit();
 cerr<<"Search index: "<<postings.size()<<" postings; "<<limit<<" indexed words/protein maximum\n";

 vector<float> length_weight(n);for(int i=0;i<n;i++)length_weight[i]=1.f/pow(max(40,(int)prot[i].s.size()),.35);
 vector<uint8_t> word_weight(key_space);for(uint32_t k=0;k<key_space;k++)word_weight[k]=max(1,12-(int)log2(frequency[k]+1));
 vector<uint32_t>().swap(frequency);
 const int maxcand=max(8,(int)opt("CEDAR_CAND",unique<3000?500:192)),baseband=max(4,(int)opt("CEDAR_BAND",48));
 const int min_ungap=opt("CEDAR_UNGAP",40),min_score=opt("CEDAR_SCORE",55);
 const float min_cov=opt("CEDAR_COV",.28),min_covlong=opt("CEDAR_COVLONG",0.),min_norm=opt("CEDAR_NORM",.07);
 atomic<int> next(0);vector<vector<SearchJob>> candidate_jobs(threads);

 vector<thread> pool;
 for(int t=0;t<threads;t++)pool.emplace_back([&,t]{
  vector<int> votes(n,0),which(n,-1),touched;vector<Cand> cand;
  vector<int> speciesbest(species,-1),targetspecies;
  while(true){int qi=next.fetch_add(1);if(qi>=unique)break;int q=representatives[qi];
   auto words=allseeds(prot[q],10000000);touched.clear();
   for(auto s:words){uint32_t begin=offsets[s.key],end=offsets[s.key+1];
    int weight=word_weight[s.key];
    for(uint32_t z=begin;z<end;z++){
     int p=postings[z]>>32;if(p==q)continue;
     if(!votes[p])touched.push_back(p);
     votes[p]+=weight;
    }
   }
   cand.clear();
   for(int p:touched)if(votes[p]>=8)cand.push_back({p,votes[p]*length_weight[p]});

   vector<Cand> selected;
   auto better=[](auto a,auto b){return a.v!=b.v?a.v>b.v:a.p<b.p;};
   if((int)cand.size()>maxcand){
    // Half of the budget searches the closest proteins. The rest searches
    // distinct genomes, including deterministic genome landmarks.
    int close=maxcand/2;
    partial_sort(cand.begin(),cand.begin()+close,cand.end(),better);
    selected.assign(cand.begin(),cand.begin()+close);
    for(auto c:selected)which[c.p]=0;
    targetspecies.clear();
    for(int j=close;j<(int)cand.size();j++){
     int sp=prot[cand[j].p].sp;int old=speciesbest[sp];
     if(old<0){speciesbest[sp]=j;targetspecies.push_back(sp);}else if(better(cand[j],cand[old]))speciesbest[sp]=j;
    }
    vector<Cand> diverse;for(int sp:targetspecies)diverse.push_back(cand[speciesbest[sp]]);
    sort(diverse.begin(),diverse.end(),better);
    int keep=min((int)diverse.size(),maxcand/4);
    for(int j=0;j<keep;j++){selected.push_back(diverse[j]);which[diverse[j].p]=0;}
    sort(diverse.begin()+keep,diverse.end(),[](auto a,auto b){uint64_t x=mix(prot[a.p].sp),y=mix(prot[b.p].sp);return x!=y?x<y:a.p<b.p;});

    int random_budget=maxcand/8;
    for(int j=keep;j<(int)diverse.size()&&(int)selected.size()<maxcand-random_budget;j++)if(which[diverse[j].p]<0){selected.push_back(diverse[j]);which[diverse[j].p]=0;}
    // Some old in-paralogs have a closer counterpart in every genome. A
    // query-specific reservoir keeps those lower-ranked links discoverable
    // even when an orthogroup contains more genomes than the search budget.
    priority_queue<pair<uint64_t,int>> reservoir;
    for(int j=close;j<(int)cand.size();j++)if(which[cand[j].p]<0&&cand[j].v>=.02*cand[0].v){
     uint64_t h=mix(uint64_t(q)*n+cand[j].p);
     if((int)reservoir.size()<random_budget)reservoir.push({h,j});
     else if(h<reservoir.top().first){reservoir.pop();reservoir.push({h,j});}
    }
    while(!reservoir.empty()&&(int)selected.size()<maxcand){auto c=cand[reservoir.top().second];reservoir.pop();selected.push_back(c);which[c.p]=0;}
    if((int)selected.size()<maxcand){sort(cand.begin()+close,cand.end(),better);for(int j=close;j<(int)cand.size()&&(int)selected.size()<maxcand;j++)if(which[cand[j].p]<0){selected.push_back(cand[j]);which[cand[j].p]=0;}}
    for(int sp:targetspecies)speciesbest[sp]=-1;
   }else selected=move(cand);
   for(int p:touched)votes[p]=0;
   vector<vector<Anchor>> diags(selected.size());
   for(int j=0;j<(int)selected.size();j++)which[selected[j].p]=j;
   for(auto s:words){
    for(uint32_t z=offsets[s.key];z<offsets[s.key+1];z++){
     int p=postings[z]>>32,j=which[p];if(j>=0&&p!=q)diags[j].push_back({s.pos-int(uint32_t(postings[z])),s.pos});
    }
   }
   for(int j=0;j<(int)selected.size();j++){

    int p=selected[j].p;auto& d=diags[j];sort(d.begin(),d.end(),[](auto a,auto b){return a.diag!=b.diag?a.diag<b.diag:a.pos<b.pos;});
    struct Mode{int count,diag,pos;};vector<Mode> modes;
    for(int z=0;z<(int)d.size();){int k=z+1;while(k<(int)d.size()&&d[k].diag==d[z].diag)k++;modes.push_back({k-z,d[z].diag,d[(z+k)/2].pos});z=k;}
    auto cmp=[](auto a,auto b){return a.count!=b.count?a.count>b.count:a.diag<b.diag;};
    int take=min(8,(int)modes.size());partial_sort(modes.begin(),modes.begin()+take,modes.end(),cmp);

    int ug=0,bestd=0,best_count=0;vector<pair<int,int>> scored;
    for(int k=0;k<take;k++){int score=anchored_ungap(prot[q],prot[p],modes[k].diag,modes[k].pos);scored.push_back({score,k});if(score>ug){ug=score;bestd=modes[k].diag;best_count=modes[k].count;}}
    if(d.size()>=2&&ug>=min_ungap){
     int low=bestd,high=bestd;
     for(auto x:scored){auto m=modes[x.second];if(x.first>=.65*ug&&m.count>=max(3,best_count/5)&&abs(m.diag-bestd)<=320){low=min(low,m.diag);high=max(high,m.diag);}}
     int diag=(low+high)/2,band=baseband+(high-low+1)/2;
     if(q<p)candidate_jobs[t].push_back({q,p,diag,band,ug});else candidate_jobs[t].push_back({p,q,-diag,band,ug});
    }which[p]=-1;
   }
  }
 });

 for(auto& t:pool)t.join();
 pool.clear();
 vector<SearchJob> jobs;size_t job_count=0;for(auto& v:candidate_jobs)job_count+=v.size();jobs.reserve(job_count);
 for(auto& v:candidate_jobs){jobs.insert(jobs.end(),v.begin(),v.end());vector<SearchJob>().swap(v);}
 sort(jobs.begin(),jobs.end(),[](auto a,auto b){return a.a!=b.a?a.a<b.a:(a.b!=b.b?a.b<b.b:(a.ungap!=b.ungap?a.ungap>b.ungap:(a.diag!=b.diag?a.diag<b.diag:a.band<b.band)));});
 vector<PairJob> pairs;pairs.reserve(jobs.size());
 for(size_t i=0;i<jobs.size();){size_t j=i+1;while(j<jobs.size()&&jobs[j].a==jobs[i].a&&jobs[j].b==jobs[i].b)j++;
  auto a=jobs[i];PairJob p{a.a,a.b,a.diag,a.band,0,0};
  if(j>i+1){auto b=jobs[i+1];int low=min(a.diag-a.band,b.diag-b.band),high=max(a.diag+a.band,b.diag+b.band),span=(high-low+1)/2;
   if(span<=256){p.diag=(low+high)/2;p.band=span;}else{p.diag2=b.diag;p.band2=b.band;}}
  pairs.push_back(p);i=j;
 }
 vector<SearchJob>().swap(jobs);
 // The posting index is no longer needed while alignments run.
 vector<uint64_t>().swap(postings);vector<uint32_t>().swap(offsets);vector<uint8_t>().swap(word_weight);
 vector<vector<Hit>> outputs(threads);next=0;atomic<uint64_t> fast_count(0);
 size_t pair_count=pairs.size();double database_residues=0;for(auto& p:prot)database_residues+=p.s.size();
 for(int t=0;t<threads;t++)pool.emplace_back([&,t]{
  while(true){int z=next.fetch_add(1);if(z>=(int)pairs.size())break;auto job=pairs[z];int q=job.a,p=job.b;

   auto a=ungapped_alignment(prot[q],prot[p],job.diag);
   float fastnorm=a.score/sqrt(prot[q].self*prot[p].self+1);
   bool shortcut=fastnorm>.8&&a.alen>.95*max(prot[q].s.size(),prot[p].s.size())&&a.ident>.75*a.alen;
   if(shortcut)fast_count++;
   else{
    a=bandalign(prot[q],prot[p],job.diag,job.band);
    if(job.band2){auto b=bandalign(prot[q],prot[p],job.diag2,job.band2);if(b.score>a.score)a=b;}
   }
   float ca=(float)(a.ae-a.ai)/max(1,(int)prot[q].s.size()),cb=(float)(a.be-a.bi)/max(1,(int)prot[p].s.size());
   float norm=a.score/sqrt(prot[q].self*prot[p].self+1);
   // A database-size filter limits accidental matches of short proteins.
   // It is an approximate significance screen, not a reported E-value.
   double score_cutoff=max(double(min_score),(log(max(1.,.041*database_residues*min(prot[q].s.size(),prot[p].s.size())))+log(1000.))/.267);
   bool coverage_ok=max(ca,cb)>=min_cov||(max(ca,cb)>=.2&&a.alen>=60&&a.ident>=.5*a.alen);
   if(a.score>=score_cutoff&&coverage_ok&&min(ca,cb)>=min_covlong&&norm>=min_norm)outputs[t].push_back({q,p,a.score,a.alen,a.ident,norm,ca,cb});
  }
 });
 for(auto& t:pool)t.join();
 vector<Hit> edges;for(auto& v:outputs){edges.insert(edges.end(),v.begin(),v.end());vector<Hit>().swap(v);}
 vector<PairJob>().swap(pairs);

 vector<Hit> expanded;
 for(auto x:edges){
  for(int a:copies[x.a]){
   Hit y=x;y.a=min(a,x.b);y.b=max(a,x.b);if(a>x.b)swap(y.cova,y.covb);expanded.push_back(y);
  }
  for(int b:copies[x.b])if(b!=x.b){
   Hit y=x;y.a=min(x.a,b);y.b=max(x.a,b);if(x.a>b)swap(y.cova,y.covb);expanded.push_back(y);
  }
 }
 for(int rep:representatives)for(int p:copies[rep])if(p!=rep){int len=prot[rep].s.size();expanded.push_back({rep,p,(int)prot[rep].self,len,len,1,1,1});}
 sort(expanded.begin(),expanded.end(),[](const Hit&a,const Hit&b){return a.a!=b.a?a.a<b.a:(a.b!=b.b?a.b<b.b:a.score>b.score);});
 expanded.erase(std::unique(expanded.begin(),expanded.end(),[](auto a,auto b){return a.a==b.a&&a.b==b.b;}),expanded.end());
 cerr<<"Search candidates: "<<job_count<<" directed, "<<pair_count<<" unique pairs, "<<fast_count<<" ungapped shortcuts; retained "<<expanded.size()<<" homology edges\n";return expanded;

}
struct DSU{vector<int> p,sz;DSU(int n):p(n),sz(n,1){iota(p.begin(),p.end(),0);}int find(int i){while(i!=p[i]){p[i]=p[p[i]];i=p[i];}return i;}void join(int i,int j){i=find(i);j=find(j);if(i==j)return;if(sz[i]<sz[j]||(sz[i]==sz[j]&&i>j))swap(i,j);p[j]=i;sz[i]+=sz[j];}};


using BestScores=vector<vector<pair<int,float>>>;
float bestscore(const BestScores& best,int protein,int genome){
 const auto& v=best[protein];
 auto it=lower_bound(v.begin(),v.end(),genome,[](const auto& x,int g){return x.first<g;});
 return it!=v.end()&&it->first==genome?it->second:0.f;
}

// Infer the deepest species split from reciprocal sequence similarities.
// A small deterministic reservoir keeps this step bounded in the number of edges.
vector<int> species_root(const vector<Hit>& edges,const BestScores& best){
 int S=species;vector<int> side(S,0);if(S<2)return side;
 struct Obs{uint64_t hash;float distance;};
 unordered_map<uint64_t,vector<Obs>> samples;
 const int cap=128;
 auto add_observation=[&](int a,int b,uint64_t hash,float distance){
  if(a>b)swap(a,b);
  auto& v=samples[uint64_t(a)*S+b];Obs o{hash,distance};
  auto cmp=[](auto a,auto b){return a.hash<b.hash;};
  if(v.size()<cap){v.push_back(o);push_heap(v.begin(),v.end(),cmp);}
  else if(o.hash<v.front().hash){pop_heap(v.begin(),v.end(),cmp);v.back()=o;push_heap(v.begin(),v.end(),cmp);}
 };

 // For identical copies with the same genome-presence pattern, only its
 // bottom 128 hashes can enter any pair's bottom-128 reservoir. Collapsing
 // those repeated patterns avoids expanding every conserved gene across
 // every genome pair, without changing which observations are retained.
 map<vector<int>,vector<uint64_t>> shared_patterns;
 for(int rep:representatives)if(copies[rep].size()>1){
  vector<int> sp;for(int p:copies[rep])sp.push_back(prot[p].sp);sort(sp.begin(),sp.end());sp.erase(std::unique(sp.begin(),sp.end()),sp.end());
  if(sp.size()<2)continue;
  auto& hashes=shared_patterns[move(sp)];uint64_t h=mix(rep);
  if(hashes.size()<cap){hashes.push_back(h);push_heap(hashes.begin(),hashes.end());}
  else if(h<hashes.front()){pop_heap(hashes.begin(),hashes.end());hashes.back()=h;push_heap(hashes.begin(),hashes.end());}
 }
 for(auto& pattern:shared_patterns){
  const auto& sp=pattern.first;
  for(uint64_t h:pattern.second)for(int i=0;i<(int)sp.size();i++)for(int j=i+1;j<(int)sp.size();j++)add_observation(sp[i],sp[j],h,0);
 }


 for(auto& x:edges){
  int a=prot[x.a].sp,b=prot[x.b].sp;if(a==b||x.norm>.9999||min(x.cova,x.covb)<0.6)continue;
  if(x.norm<.98*bestscore(best,x.a,b)||x.norm<.98*bestscore(best,x.b,a))continue;
  if(a>b)swap(a,b);
  uint64_t key=uint64_t(a)*S+b;
  auto& v=samples[key];Obs o{mix(uint64_t(x.a)*prot.size()+x.b),float(-log(max(.01f,x.norm)))};
  if(v.size()<cap){v.push_back(o);push_heap(v.begin(),v.end(),[](auto a,auto b){return a.hash<b.hash;});}
  else if(o.hash<v.front().hash){pop_heap(v.begin(),v.end(),[](auto a,auto b){return a.hash<b.hash;});v.back()=o;push_heap(v.begin(),v.end(),[](auto a,auto b){return a.hash<b.hash;});}
 }
 // Above 4,096 genomes, avoid a dense species-distance matrix and use
 // an outlier-rooted nearest-neighbor forest as a coarse fallback.
 if(S>4096){
  // This fallback partitions a nearest-neighbor species forest below.
  vector<float> closest(S,-1);vector<int> neighbor(S,-1);
  for(auto& kv:samples){int a=kv.first/S,b=kv.first%S;double d=0;for(auto o:kv.second)d+=o.distance;d/=kv.second.size();float sim=exp(-d);
   if(sim>closest[a]){closest[a]=sim;neighbor[a]=b;}if(sim>closest[b]){closest[b]=sim;neighbor[b]=a;}}
  int anchor=0;for(int i=0;i<S;i++)if(closest[i]<closest[anchor])anchor=i;
  side[anchor]=1;for(int turn=0;turn<8;turn++)for(int i=0;i<S;i++)if(i!=anchor&&neighbor[i]>=0)side[i]=side[neighbor[i]];
  if(count(side.begin(),side.end(),1)==S)side[anchor]=0;
  return side;
 }
 vector<float> dist((size_t)S*S,10.f);for(int i=0;i<S;i++)dist[(size_t)i*S+i]=0;
 vector<float> observed;
 for(auto& kv:samples){auto& v=kv.second;vector<float> d;for(auto o:v)d.push_back(o.distance);nth_element(d.begin(),d.begin()+d.size()/2,d.end());float med=d[d.size()/2];int a=kv.first/S,b=kv.first%S;dist[(size_t)a*S+b]=dist[(size_t)b*S+a]=med;observed.push_back(med);}
 float missing=2.;if(!observed.empty()){sort(observed.begin(),observed.end());missing=observed[min(observed.size()-1,observed.size()*9/10)]*1.2f;}
 for(int a=0;a<S;a++)for(int b=0;b<S;b++)if(dist[(size_t)a*S+b]>9)dist[(size_t)a*S+b]=missing;
 struct Node{float d;int a,b;bool operator>(const Node& o)const{return d!=o.d?d>o.d:(a!=o.a?a>o.a:b>o.b);}};
 priority_queue<Node,vector<Node>,greater<Node>> q;
 vector<vector<int>> members(S);vector<int> size(S,1);vector<bool> alive(S,true);
 // A lazy heap of all pair distances gives O(S^2 log S) tree construction.
 for(int a=0;a<S;a++){members[a].push_back(a);for(int b=a+1;b<S;b++)q.push({dist[(size_t)a*S+b],a,b});}
 int remain=S;
 while(remain>2&&!q.empty()){
  auto x=q.top();q.pop();int a=x.a,b=x.b;
  if(!alive[a]||!alive[b]||x.d!=dist[(size_t)a*S+b])continue;
  int na=size[a],nb=size[b];
  for(int k=0;k<S;k++)if(alive[k]&&k!=a&&k!=b){float d=(dist[(size_t)a*S+k]*na+dist[(size_t)b*S+k]*nb)/(na+nb);dist[(size_t)a*S+k]=dist[(size_t)k*S+a]=d;q.push({d,min(a,k),max(a,k)});}
  size[a]+=size[b];members[a].insert(members[a].end(),members[b].begin(),members[b].end());vector<int>().swap(members[b]);alive[b]=false;remain--;
 }
 int first=-1;for(int a=0;a<S;a++)if(alive[a]){if(first<0)first=a;else for(int g:members[a])side[g]=1;}
 cerr<<"Species root split: "<<count(side.begin(),side.end(),0)<<" | "<<count(side.begin(),side.end(),1)<<" genomes\n";
 if(const char* path=getenv("CEDAR_ROOT")){ofstream f(path);for(int i=0;i<S;i++)f<<i<<'\t'<<side[i]<<'\n';}
 return side;
}
vector<int> cluster(const vector<Hit>& e){

 int n=prot.size();BestScores best(n);vector<float> cross(n,0);vector<int> degree(n,0);
 for(auto& x:e){degree[x.a]++;degree[x.b]++;}
 for(int i=0;i<n;i++)best[i].reserve(degree[i]);
 for(auto& x:e){
  int a=x.a,b=x.b,sa=prot[a].sp,sb=prot[b].sp;
  best[a].push_back({sb,x.norm});best[b].push_back({sa,x.norm});
  if(sa!=sb){cross[a]=max(cross[a],x.norm);cross[b]=max(cross[b],x.norm);}
 }
 for(auto& v:best){
  sort(v.begin(),v.end());size_t out=0;
  for(size_t i=0;i<v.size();){size_t j=i+1;while(j<v.size()&&v[j].first==v[i].first)j++;v[out++]=v[j-1];i=j;}
  v.resize(out);
 }
 vector<int>().swap(degree);
 vector<float> positive_cross;for(float x:cross)if(x>0)positive_cross.push_back(x);
 float orphan_cutoff=.6;
 if(!positive_cross.empty()){nth_element(positive_cross.begin(),positive_cross.begin()+positive_cross.size()/2,positive_cross.end());orphan_cutoff=max(.4f,.8f*positive_cross[positive_cross.size()/2]);}
 DSU d(n);if(species==1){vector<int> out(n);iota(out.begin(),out.end(),0);return out;}
 double ratio=opt("CEDAR_RATIO",0.92);
 for(auto& x:e){int a=x.a,b=x.b,sa=prot[a].sp,sb=prot[b].sp;
  bool ok=sa!=sb?(x.norm>=ratio*bestscore(best,a,sb)&&x.norm>=ratio*bestscore(best,b,sa)):((max(cross[a],cross[b])>0&&x.norm>=ratio*max(cross[a],cross[b]))||(cross[a]==0&&cross[b]==0&&x.norm>=orphan_cutoff&&min(x.cova,x.covb)>.8));
  if(ok)d.join(a,b);
 }
 auto side=species_root(e,best);
 vector<float> rootcross(n,0);for(auto& x:e)if(side[prot[x.a].sp]!=side[prot[x.b].sp]){rootcross[x.a]=max(rootcross[x.a],x.norm);rootcross[x.b]=max(rootcross[x.b],x.norm);}
 vector<int> masks(n,0);
 for(int i=0;i<n;i++)masks[d.find(i)]|=1<<side[prot[i].sp];
 // Partial subtrees attach through their strongest match outside the species
 // already represented in the subtree. Two root-spanning cores stay separate.
 struct Link{float weight;int a,b;};
 for(int turn=0;turn<4;turn++){
  vector<unordered_set<int>> present(n);
  for(int i=0;i<n;i++)present[d.find(i)].insert(prot[i].sp);
  vector<float> ext(n,0);
  for(int i=0;i<n;i++){int r=d.find(i);if(masks[r]==3)continue;for(auto x:best[i])if(!present[r].count(x.first))ext[i]=max(ext[i],x.second);}
  vector<Link> links;
  for(auto& x:e){int a=x.a,b=x.b,ga=d.find(a),gb=d.find(b);if(ga==gb||(masks[ga]==3&&masks[gb]==3))continue;

   auto permitted=[&](int p,int target,int gp,int gt,float cp,float ct){
    if(masks[gp]==3)return false;
    bool external=ext[p]>0&&x.norm>=.8*ext[p];
    bool dated=masks[gt]==3&&side[prot[p].sp]==side[prot[target].sp]&&rootcross[target]>0&&x.norm>=.8*rootcross[target];
    if(!external&&!dated)return false;
    // A lone full-length copy in a genome already represented by the core
    // needs evidence that it is as recent as the cross-root orthologs.
    if(present[gp].size()==1&&masks[gt]==3&&present[gt].count(prot[p].sp)&&min(cp,ct)>.65&&rootcross[target]>0&&x.norm<.5*rootcross[target])return false;
    return true;
   };
   if(permitted(a,b,ga,gb,x.cova,x.covb)||permitted(b,a,gb,ga,x.covb,x.cova))links.push_back({x.norm,a,b});
  }
  sort(links.begin(),links.end(),[](auto a,auto b){return a.weight!=b.weight?a.weight>b.weight:(a.a!=b.a?a.a<b.a:a.b<b.b);});
  int joins=0;
  for(auto x:links){int a=d.find(x.a),b=d.find(x.b);if(a==b||(masks[a]==3&&masks[b]==3))continue;int mask=masks[a]|masks[b];d.join(a,b);masks[d.find(a)]=mask;joins++;}
  if(!joins)break;
 }
 vector<int> out(n);for(int i=0;i<n;i++)out[i]=d.find(i);return out;
}
int main(int argc,char** argv){try{
 if(argc!=4){cerr<<"Usage: run.sh proteomes.tar out.tsv threads\n";return 2;}
 int threads=max(1,atoi(argv[3]));for(int i=0;i<256;i++)enc[i]=20;for(int i=0;i<21;i++)enc[(unsigned char)alphabet[i]]=i;
 vector<string> groups={"AG","RKH","DENQ","ILMV","FYW","ST","C","P"};fill(red,red+21,8);for(int i=0;i<(int)groups.size();i++)for(char c:groups[i])red[enc[(int)c]]=i;
 auto start=chrono::steady_clock::now();readtar(argv[1]);if(prot.empty())throw runtime_error("No proteins found");cerr<<"CedarGrove: "<<prot.size()<<" proteins, "<<species<<" genomes\n";
 auto hits=search(threads);
 if(const char* path=getenv("CEDAR_HITS")){ofstream f(path);for(auto& h:hits)f<<h.a<<'\t'<<h.b<<'\t'<<h.score<<'\t'<<h.norm<<'\t'<<h.cova<<'\t'<<h.covb<<'\t'<<h.ident<<'\t'<<h.aln<<'\n';ofstream ids(string(path)+".ids");for(auto& p:prot)ids<<p.id<<'\t'<<p.sp<<'\t'<<p.s.size()<<'\n';}
 auto labels=cluster(hits);map<int,int> names;ofstream out(argv[2]);if(!out)throw runtime_error("Cannot write output");for(int i=0;i<(int)prot.size();i++){int l=labels[i];if(!names.count(l))names[l]=names.size()+1;out<<"CG"<<names[l]<<'\t'<<prot[i].id<<'\n';}
 out.flush();if(!out)throw runtime_error("Failed to finish output");
 cerr<<"Wrote "<<names.size()<<" groups in "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" s\n";
 }catch(exception& e){cerr<<e.what()<<'\n';return 1;}return 0;}
