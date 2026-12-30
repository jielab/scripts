// Sorted three-way merge. Reuse the production VCF reader and Number=A parser.
#define main legacy_atlas_entry
#include "avi_stream.cpp"
#undef main
#include <random>
#include <numeric>
#include <tuple>
#include <set>
#include <array>
#include <limits>
using Key=tuple<string,int,int,int,string>;
struct Cell{long n=0,scored=0,high=0;double logaf=0,sum=0,sq=0;};
map<Key,Cell> bins;
map<string,long> qc;
const vector<double> cuts={1e-6,3e-6,1e-5,3e-5,.0001,.0003,.001,.003,.01,.03,.10,.30,.50};
bool base(const string&s){return s.size()==1 && string("ACGT").find(s)!=string::npos;}
struct Alt{string b;double f;long ac,an;};
#include "../../0f/allele_frequency.hpp"
#include "rank_cells.hpp"
struct Track{
 Reader z; string chrom,name; map<string,int> col; vector<string> v; int pcol;
 long pos=0;
 Track(string fn,string c,string group):z(fn),chrom(c),name(group){
  string s;if(!z.line(s))throw runtime_error("Empty summary");
  auto h=split(s,'\t');for(size_t i=0;i<h.size();i++)col[h[i]]=i;
  pcol=col.at("population");next();
 }
 const string& field(const string&k){return v.at(col.at(k));}
 void next(){
  string s;while(z.line(s)){
   size_t j=0;for(int i=0;i<pcol;i++){j=s.find('\t',j);if(j==string::npos)throw runtime_error("Short summary");++j;}
   if(s.compare(j,4,"ALL\t"))continue;
   // The evidence annotation columns at the end are not needed.
   size_t end=j;for(int i=0;i<23 && end!=string::npos;i++){end=s.find('\t',end);if(end!=string::npos)++end;}
   v=split(s.substr(0,end),'\t');
   long p=stol(field("pos"));
   if(p<=pos||canonical(field("chrom"))!=chrom)throw runtime_error("Summary chromosome, order or uniqueness failure");
   pos=p;qc[name+"_positions"]++;return;
  }pos=numeric_limits<long>::max();
 }
 vector<Alt> decode(){
  const string&r=field("ref");if(!base(r)){qc[name+"_bad_ref"]++;return {};}
  if(field("alts").empty()||field("alts")=="."){qc[name+"_no_alt"]++;return {};}
  auto a=split(field("alts"),',');bool g=name=="gnomad";
  auto b=split(field(g?"alt_acs":"alt_afs"),',');auto n=split(field("alt_ans"),',');
  if(a.size()!=b.size()||(g&&n.size()!=a.size()))throw runtime_error("Misaligned summary ALT fields");
  vector<Alt> out;set<string> seen={r};
  for(size_t i=0;i<a.size();++i){
   if(!base(a[i])||!seen.insert(a[i]).second){qc[name+"_invalid_site"]++;return {};}
   auto na=[](string u){return u=="NA"||u.empty()||u=="."||u=="None";};
   if(na(b[i])||(g&&na(n[i]))){qc[name+"_unknown_excluded"]++;return {};}
   long ac=g?allele_frequency::integer_count(b[i]):0,an=g?allele_frequency::integer_count(n[i]):0;
   double f=g?allele_frequency::count_af(ac,an):stod(b[i]);
   if(!allele_frequency::valid(f)){
     if(g){qc[name+"_invalid_count"]++;return {};}
     throw runtime_error("AF outside [0,1]");
   }
   if(f>0)out.push_back({a[i],f,ac,an});
  }
  sort(out.begin(),out.end(),[](Alt a,Alt b){return a.f>b.f;});
  if(out.empty())return {};
  if(rankcells::tied(out))qc[name+"_AF_tie_excluded"]++;
  return out;
 }
};
int main(int argc,char**argv){try{
 if(argc!=7&&argc!=8)throw runtime_error("chrom gnomad allofus atlas outdir sample_cap");
 string chrom=canonical(argv[1]),d=argv[5];
 Track gn(argv[2],chrom,"gnomad"),ao(argv[3],chrom,"allofus");
 Reader z(argv[4]);string s;long last=0;bool header=false;
 long cap0=stol(argv[6]),cap2=argc==8?stol(argv[7]):cap0;if(cap0<1||cap2<1)throw runtime_error("invalid cap");
 array<vector<string>,4> sample;long eligible[4]={};
 mt19937_64 rng(7122026+accumulate(chrom.begin(),chrom.end(),0UL,[](unsigned long x,char c){return 31*x+c;}));
 array<mt19937_64,4> draw={mt19937_64(rng()),mt19937_64(rng()),mt19937_64(rng()),mt19937_64(rng())};
 auto merge=[&](long p,const string&ref,const map<string,double>&avi,const string&ctx,const map<string,double>&sp){
  vector<Alt> G,A;
  for(Track*t:{&gn,&ao}){
   if(t->pos!=p)continue;
   auto x=t->decode();if(x.empty())continue;
   if(ref.empty())qc[t->name+"_no_atlas"]++;
   else if(ref!=t->field("ref")){qc[t->name+"_atlas_ref_conflict"]++;continue;}
   int k=x.size();if(t==&gn)G=x;else A=x;
   if(rankcells::tied(x))continue;
   for(int i=0;i<k;i++){
    Alt &u=x[i];int j=upper_bound(cuts.begin(),cuts.end(),u.f)-cuts.begin();
    auto&v=bins[{t->name,i+1,k,j,t->field("ref")+u.b}];
    v.n++;
    auto found=avi.find(u.b);if(found!=avi.end()&&isfinite(found->second)){
     double sc=found->second;v.logaf+=log10(u.f);v.sum+=sc;v.sq+=sc*sc;v.scored++;v.high+=sc>=10;
    }
   }
  }
  rankcells::observe(chrom,ctx,G,A,avi,sp);
  if(rankcells::tied(G))G.clear();
  if(rankcells::tied(A))A.clear();
  if(!G.empty() && G.back().ac>=5 && any_of(G.begin(),G.end(),[](const Alt&u){return u.ac<5;}))
      qc["excluded_AC5_discordant_AN"]++;
  // Contemporary rank is frozen before ancient panel lookup. No selection by AVI.
  if(!G.empty() && chrom!="chrX" && chrom!="chrY" && chrom!="chrM" && all_of(G.begin(),G.end(),[](const Alt&v){return v.ac>=5;})){
   int k=G.size();long cap=k==2?cap2:cap0;long n=++eligible[k];
   long pick=n<=cap?n-1:uniform_int_distribution<long>(0,n-1)(draw[k]);
   if(pick<cap){
    bool agree=(gn.pos==ao.pos&&gn.field("ref")==ao.field("ref")&&G.size()==A.size());
    for(int i=0;agree&&i<k;i++)agree=G[i].b==A[i].b;
    ostringstream o;o<<chrom<<'\t'<<p<<'\t'<<gn.field("ref")<<'\t'<<k<<'\t'<<agree<<'\t'<<(ctx.empty()?string("NNN"):ctx);
    for(auto &u:G)o<<'\t'<<u.b<<'\t'<<u.ac<<'\t'<<u.an;
    for(int i=k;i<3;i++)o<<"\t.\t0\t0";
    for(auto &u:G){o<<'\t';auto it=avi.find(u.b);if(it!=avi.end()&&isfinite(it->second))o<<setprecision(12)<<it->second;else o<<"NA";}
    for(int i=k;i<3;i++)o<<"\tNA";
    if(n<=cap)sample[k].push_back(o.str());else sample[k][pick]=o.str();
   }
  }
  if(gn.pos==p)gn.next();
  if(ao.pos==p)ao.next();
 };
 // Delay an observed Atlas row by one position to collect both flanking REF bases.
 string prevBase="N",pendingRef,pendingLeft;long pending=0;
 map<string,double> pendingAVI,pendingSp;
 auto flush=[&](long next,const string&right){
   if(!pending)return;
   merge(pending,pendingRef,pendingAVI,pendingLeft+pendingRef+(next==pending+1?right:"N"),pendingSp);
   pending=0;pendingAVI.clear();pendingSp.clear();
 };
 while(z.line(s)){
  if(s.empty())continue;
  if(s[0]=='#'){
   if(s.rfind("#CHROM",0)==0)header=true;
   if(s.rfind("##reference=",0)==0&&(s.find("GRCh37")!=string::npos||s.find("hg19")!=string::npos))throw runtime_error("Check Atlas build");
   continue;
  }
  if(!header)throw runtime_error("Missing VCF header");
  auto a=split(s,'\t');if(a.size()<8)throw runtime_error("Short Atlas row");
  if(canonical(a[0])!=chrom)continue;
  long p=stol(a[1]);if(p<=last)throw runtime_error("Require sorted merged Atlas VCF");string left=p==last+1?prevBase:"N";
  prevBase=base(a[3])?a[3]:"N";last=p;
  flush(p,prevBase);
  while(min(gn.pos,ao.pos)<p)merge(min(gn.pos,ao.pos),"",{},"",{});
  if(!base(a[3]))continue;
  auto alt=split(a[4],',');auto val=scores(tag(a[7],"AG_AVI_PHRED"),alt.size());
  map<string,double> m;int complete=0;
  for(size_t j=0;j<alt.size();j++){
   if(!base(alt[j])||alt[j]==a[3]||!m.emplace(alt[j],val[j]).second)throw runtime_error("Invalid Atlas SNV set");
   complete+=isfinite(val[j]);
  }
  qc["atlas_SNV_positions"]++;qc["potential_substitutions"]+=3;qc["listed_substitutions"]+=m.size();
  qc["finite_PHRED"]+=complete;qc["complete_triads"]+=complete==3;
  if(min(gn.pos,ao.pos)==p){
    pending=p;pendingRef=a[3];pendingLeft=left;pendingAVI=move(m);
    auto splice=scores(tag(a[7],"AG_SPLICE"),alt.size());
    for(size_t j=0;j<alt.size();j++)if(isfinite(splice[j]))pendingSp.emplace(alt[j],splice[j]);
  }
 }
 flush(0,"N");
 while(min(gn.pos,ao.pos)<numeric_limits<long>::max())merge(min(gn.pos,ao.pos),"",{},"",{});
 if(!last||!qc["finite_PHRED"]||!qc["gnomad_positions"]||!qc["allofus_positions"])throw runtime_error("Missing summary or PHRED data for "+chrom);
 rankcells::write_cells(d,chrom);
 ofstream b(d+"/bins.tsv"),t(d+"/panel.tsv"),q(d+"/qc.tsv");
 b<<"chrom\tcohort\trank\tmultiplicity\tbin\tsubstitution\tn\tscored\thigh\tlogaf\tsum\tsq\n"<<setprecision(15);
 for(auto &r:bins){
  auto [group,i,k,j,sub]=r.first;auto &v=r.second;
  b<<chrom<<'\t'<<group<<'\t'<<i<<'\t'<<k<<'\t'<<j<<'\t'<<sub<<'\t'<<v.n<<'\t'<<v.scored<<'\t'<<v.high<<'\t'<<v.logaf<<'\t'<<v.sum<<'\t'<<v.sq<<'\n';
 }
 t<<"chrom\tpos\tref\tk\tagree\tcontext\tb1\tac1\tan1\tb2\tac2\tan2\tb3\tac3\tan3\tavi1\tavi2\tavi3\n";
 for(int k=1;k<=3;k++){qc["eligible_k"+to_string(k)]=eligible[k];for(auto &l:sample[k])t<<l<<'\n';}
 q<<"chrom\tmetric\tvalue\n";for(auto &r:qc)q<<chrom<<'\t'<<r.first<<'\t'<<r.second<<'\n';
 b.close();t.close();q.close();if(!b||!t||!q)throw runtime_error("Cannot write chromosome tables");return 0;
}catch(exception&e){cerr<<"spectrum: "<<e.what()<<'\n';return 1;}}
