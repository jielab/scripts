#include "../../0f/allele_frequency.hpp"
#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
struct Reader {
 gzFile f; char buf[65536];
 explicit Reader(const string&p){f=gzopen(p.c_str(),"rb");if(!f)throw runtime_error("Cannot open "+p);gzbuffer(f,4*1024*1024);}
 bool line(string&s){s.clear();while(gzgets(f,buf,sizeof(buf))){s+=buf;if(!s.empty()&&s.back()=='\n'){s.pop_back();if(!s.empty()&&s.back()=='\r')s.pop_back();return true;}}int e=0;const char*m=gzerror(f,&e);if(e!=Z_OK&&e!=Z_STREAM_END)throw runtime_error(m);return !s.empty();}
 ~Reader(){gzclose(f);}
};
vector<string> split(const string&s,char sep){vector<string>r;size_t a=0,b;while((b=s.find(sep,a))!=string::npos){r.push_back(s.substr(a,b-a));a=b+1;}r.push_back(s.substr(a));return r;}
string tag(const string&s,const string&key){string find=key+"=";size_t a=s.find(find);while(a!=string::npos&&a>0&&s[a-1]!=';')a=s.find(find,a+1);if(a==string::npos)return ".";a+=find.size();size_t b=s.find(';',a);return s.substr(a,b==string::npos?b:b-a);}
vector<double> scores(const string&s,size_t n){auto p=split(s,',');vector<double>v(n,NAN);if(s==".")return v;if(p.size()!=n)throw runtime_error("Number=A score cardinality differs from ALT");for(size_t i=0;i<n;i++){if(p[i]=="."||p[i].empty())continue;size_t end;v[i]=stod(p[i],&end);if(end!=p[i].size()||!isfinite(v[i]))throw runtime_error("Invalid score");}return v;}
string canonical(string c){if(c.rfind("chr",0)==0)c=c.substr(3);if(c=="MT")c="M";return "chr"+c;}
// GRCh38, one sorted autosome per process. Reader/VCF routines above from f/avi_stream.cpp.
// No archive, network service or Python API is needed by the native reader.
#include <array>
#include <set>
#include <tuple>
#include <limits>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <unordered_set>
using U=uint64_t;
const string DNA="ACGT";
const long END=1000000000;
const string cohorts[]={"gnomad","allofus"};
string chr;
map<string,long> qc;
void check(bool b,const char*why){if(!b)throw runtime_error(why);}
int id(char b){auto i=DNA.find(b);if(i==string::npos)throw runtime_error("Invalid base");return int(i);}
bool base(const string&s){return s.size()==1&&DNA.find(s[0])!=string::npos;}
double number(const string&s){
    if(s.empty()||s=="."||s=="NA"||s=="nan"||s=="None"||s=="NULL"||s=="N/A")return NAN;
    size_t i;auto v=stod(s,&i);check(i==s.size()&&isfinite(v),"Invalid number");return v;
}
struct Alt{double af=0;int b=-1;};
struct Site{
    int k=0,ref=-1;Alt a[3];bool clean=true,tie=false;
};
struct Track{
    Reader z;string name;map<string,int> c;
    vector<string> row;long pos=0;int pop,stop=0;bool g;
    vector<int> hq_positions;size_t cursor=0;ofstream subset;
    Track(string path,int co,string panel,string work):z(path),name(cohorts[co]),g(co==0),subset(work+"/"+cohorts[co]+".tsv"){
        subset<<"pos\tref\tbase\tAF\trank\n"<<setprecision(16);
        if(!panel.empty()){
            ifstream h(panel+"/"+chr+".hq");int x;string tail;
            while(h>>x){if(hq_positions.empty()||hq_positions.back()!=x)hq_positions.push_back(x);getline(h,tail);}
        }
        string l;check(z.line(l),"No summary header");auto h=split(l,'\t');
        for(int i=0;i<int(h.size());++i)c[h[i]]=i;
        for(auto k:{"population","chrom","pos","ref","alts","alt_acs","alt_ans","alt_afs","flags"})stop=max(stop,c.at(k));
        pop=c.at("population");next();
    }
    const string& get(const char*k){return row.at(c.at(k));}
    void next(){
        string line;
        while(z.line(line)){
            size_t j=0;
            for(int i=0;i<pop;++i){j=line.find('\t',j);check(j!=string::npos,"Short summary");++j;}
            bool isall=!line.compare(j,4,"ALL\t");
            if(!isall&&(cursor>=hq_positions.size()||line.compare(j,4,g?"NFE\t":"EUR\t")))continue;
            if(!isall&&c.at("pos")==1){
                size_t a=line.find('\t');int x=atoi(line.c_str()+a+1);
                while(cursor<hq_positions.size()&&hq_positions[cursor]<x)++cursor;
                if(cursor==hq_positions.size()||hq_positions[cursor]!=x)continue;
            }
            size_t e=j;
            for(int i=pop;i<=stop;++i){e=line.find('\t',e);if(e==string::npos)break;++e;}
            row=split(line.substr(0,e),'\t');long p=stol(get("pos"));
            if(!isall){
                if(c.at("pos")!=1&&!binary_search(hq_positions.begin(),hq_positions.end(),p))continue;
                check(canonical(get("chrom"))==chr,"Subgroup chromosome mismatch");
                if(get("alts").find(',')==string::npos)continue;
                auto obs=decode(true);
                if(obs.clean&&!obs.tie&&obs.k>=2){
                    for(int i=0;i<obs.k;++i)subset<<p<<'\t'<<DNA[obs.ref]<<'\t'<<DNA[obs.a[i].b]<<'\t'<<obs.a[i].af<<'\t'<<(i+1)<<'\n';
                }
                continue;
            }
            check(pos<p&&p<END&&canonical(get("chrom"))==chr,"Summary must be unique, sorted and on the requested chromosome");
            pos=p;qc[name+"_ALL"]++;return;
        }
        pos=END;
    }
    Site invalid(){qc[name+"_invalid_multiallelic_record"]++;return {};}
    Site decode(bool sub=false){
        static const set<string> bad={"REF_conflict","filtered_record_at_site","mixed_or_duplicate_ALT_record",
            "conflicting_ALT_summary","conflicting_or_invalid_ALT_summary","invalid_AC_AN_AF","ALT_AC_sum_exceeds_AN"};
        if(!base(get("ref")))return invalid();
        auto a=split(get("alts"),','),v=split(get(g?"alt_acs":"alt_afs"),','),n=split(get("alt_ans"),',');
        if(a.size()!=v.size()||a.size()>3||(g&&a.size()!=n.size()))return invalid();
        double sum=0;Site x;x.ref=id(get("ref")[0]);int used=1<<x.ref;
        for(size_t j=0;j<a.size();++j){
            if(!base(a[j]))return invalid();
            int b=id(a[j][0]);if(used&(1<<b))return invalid();used|=1<<b;
            double f=number(v[j]);
            if(g)f=allele_frequency::count_af(f,number(n[j]));
            if(!allele_frequency::valid(f))return invalid();
            if(f>0){sum+=f;x.a[x.k++]={f,b};}
        }
        for(int i=1;i<x.k;++i)for(int j=i;j>0&&x.a[j].af>x.a[j-1].af;--j)swap(x.a[j],x.a[j-1]);
        for(int i=1;i<x.k;++i)if(x.a[i].af==x.a[i-1].af)x.tie=true;
        if(x.tie&&!sub)qc[name+"_ties"]++;
        if(sum>1.000001)x.clean=false;
        for(auto&f:split(get("flags"),';'))if(bad.count(f))x.clean=false;
        return x;
    }
};
struct Mask{
    vector<pair<long,long>> v;size_t i=0;
    explicit Mask(string path){
        ifstream in(path);check(bool(in),"Cannot open BED");long l,r;
        while(in>>l>>r)v.emplace_back(l,r);
        check(in.eof(),"Bad BED");sort(v.begin(),v.end());
    }
    bool hit(long p){
        while(i<v.size()&&v[i].second<p)++i;
        return (chr=="chr6"&&p>=25000000&&p<=35000000)||(i<v.size()&&v[i].first<p);
    }
};
struct VRec{long p=0;char r='N';string s;};
struct Atlas{
    Reader z;VRec buffer[7];long last=0,idx=0;bool ended=false,header=false;
    explicit Atlas(string f):z(f){}
    void advance(long goal){
        while(!ended&&last<goal){
            VRec&r=buffer[idx%7];
            if(!z.line(r.s)){ended=true;break;}
            auto&s=r.s;
            if(s.empty())continue;
            if(s[0]=='#'){
                if(s.rfind("#CHROM",0)==0)header=true;
                if(s.rfind("##reference=",0)==0)check(s.find("GRCh37")==string::npos&&s.find("hg19")==string::npos,"Wrong Atlas build");
                continue;
            }
            auto i=s.find('\t');check(header&&i!=string::npos&&canonical(s.substr(0,i))==chr,"Bad Atlas chromosome/header");
            char* b=nullptr;long p=strtol(s.c_str()+i+1,&b,10);
            check(p>last&&p<END&&*b=='\t',"Unsorted or duplicate Atlas position");
            size_t k=s.find('\t',b-s.c_str()+1);check(k!=string::npos&&k+2<s.size(),"Short VCF record");
            r.r=s[k+2]=='\t'&&DNA.find(s[k+1])!=string::npos?s[k+1]:'N';r.p=last=p;++idx;
        }
    }
    const string* locate(long p,string&ctx){
        advance(p+3);ctx="NNNNNNN";const string* line=nullptr;
        for(auto&r:buffer)if(r.p&&abs(r.p-p)<=3){ctx[r.p-p+3]=r.r;if(r.p==p)line=&r.s;}
        return line;
    }
};
struct Scores{
    double ph[4],sp[4],raw[4];
    Scores(){for(auto v:{ph,sp,raw})fill(v,v+4,NAN);}
    bool parse(const string&s){
        auto x=split(s,'\t');check(x.size()>=8,"Short VCF row");
        auto alts=split(x[4],',');auto m=alts.size();
        if(m!=3||!base(x[3]))return false;
        auto p=scores(tag(x[7],"AG_AVI_PHRED"),m),a=scores(tag(x[7],"AG_AVI_RAW"),m),b=scores(tag(x[7],"AG_SPLICE"),m);
        int seen=1<<id(x[3][0]);
        for(int j=0;j<3;++j){
            check(base(alts[j]),"Expected three SNV alternatives");
            int k=id(alts[j][0]);check(!(seen&(1<<k)),"Duplicate or REF allele in Atlas ALT");seen|=1<<k;
            if(!isfinite(p[j]))return false;
            ph[k]=p[j];raw[k]=a[j];sp[k]=abs(b[j]);
        }
        return true;
    }
};
int code(const string&ctx,int r){
    int z=0;
    for(int i=3-r;i<=3+r;++i){if(ctx[i]=='N')return -1;z=4*z+id(ctx[i]);}
    return z;
}
struct Row{
    int pos=0,c3=-1,c5=-1,c7=-1;
    bool clean=false,agree=false;
    int k=0,b[3]={};double logaf[3]={},peer[3]={},ph[3]={},sp[3]={},raw[3]={},unused=NAN;
    int gap=0,zone=0;
};
int gap_band(double x){return x<=log2(1.25)+1e-12?0:x<=1?1:x<=2?2:x<=4?3:x<=8?4:5;}
Row make_row(int p,const string&ctx,Site&x,Site&peer,Scores&s,bool mask){
    Row r;r.pos=p;r.c3=code(ctx,1);r.c5=code(ctx,2);r.c7=code(ctx,3);r.k=x.k;
    r.clean=!mask&&x.clean;r.agree=peer.k==x.k&&peer.ref==x.ref&&peer.clean&&!peer.tie;
    for(int i=0;i<x.k;++i){
        int b=r.b[i]=x.a[i].b;r.logaf[i]=log2(x.a[i].af);r.ph[i]=s.ph[b];r.raw[i]=s.raw[b];r.sp[i]=s.sp[b];
        if(r.agree){r.agree=peer.a[i].b==b;r.peer[i]=log2(peer.a[i].af);}
    }
    if(x.k==2)r.unused=s.ph[6-x.ref-r.b[0]-r.b[1]];
    r.gap=gap_band(r.logaf[0]-r.logaf[1]);
    return r;
}
// For each contrast the same cell weight applies to both ranks. Never mix
// missing molecular scores with real zeros, or raw AVI with its PHRED transform.
constexpr int M=7;
const string measures[M]={"PHRED","ge10_pct","ge20_pct","AVI_RAW","SPLICE_abs","unused_PHRED","focal_log2AF"};
struct Sum{
    long n[M]={};double sum[M]={};
    void add(const Row&r,int j,int other=-1){
        auto get=[&](int i){return array<double,M>{r.ph[i],100.*(r.ph[i]>=10),100.*(r.ph[i]>=20),
                   r.raw[i],r.sp[i],r.unused,r.logaf[i]};};
        auto v=get(j);
        if(other>=0){auto u=get(other);for(int m=0;m<M;++m)v[m]-=u[m];}
        for(int m=0;m<M;++m)if(isfinite(v[m])){++n[m];sum[m]+=v[m];}
    }
};
struct Block{
    long cells=0,w=0,na=0,nb=0;
    double left=0,right=0,num=0;
    void push(double a,double b,long l,long r,long wt,bool paired){
        ++cells;w+=wt;na+=l;nb+=r;left+=wt*a;right+=wt*b;num+=wt*(paired?.5*(a+b):a-b);
    }
};
using BK=tuple<string,string,string,int>;
using Index=pair<U,unsigned>;
using Blocks=map<BK,Block>;
const string bins[]={"ratio_0.8_to_1","ratio_0.5_to_0.8","ratio_0.25_to_0.5","ratio_0.0625_to_0.25","ratio_0.00390625_to_0.0625","ratio_below_0.00390625"};
string chemistry(const Row&r,int a){
    int z=r.c3,m=(z/4)%4;char ref=DNA[m],alt=DNA[r.b[a]];
    if(ref=='A'||ref=='G'){ref=DNA[3-m];alt=DNA[3-r.b[a]];}
    return string(1,ref)+">"+alt;
}
string afgroup(int band){
    if(band< -64)return "01_lt_2m16";
    if(band< -56)return "02_2m16_2m14";
    if(band< -48)return "03_2m14_2m12";
    if(band< -44)return "04_2m12_2m11";
    if(band< -40)return "05_2m11_2m10";
    if(band< -36)return "06_2m10_2m9";
    if(band< -32)return "07_2m9_2m8";
    if(band< -28)return "08_2m8_2m7";
    if(band< -24)return "09_2m7_2m6";
    return "10_ge_2m6";
}
enum Design{BASE,QC,FINE,PARTNER,FIVE,SEVEN,NEARBY,SHARED,MIRROR,PAIRED,K3,MIRROR_AF,ERV_ZONE,KG_ZONE,YGB_ZONE};
const string names[]={"published","clean","fine_AF","partner","five_mer","seven_mer","local_1Mb","both_AF","mirror","paired","three_ALT","symmetric_AF","ERV_zone","tract_1kg","tract_ygb"};
void process(Design method,vector<Row>& rows,ofstream&out,string co){
    const bool paired=method==PAIRED, four=method==MIRROR_AF, k3=method==K3;
    vector<Index> ix;ix.reserve((paired?1:2)*rows.size());
    for(unsigned i=0;i<rows.size();++i){
        const Row&r=rows[i];
        if((r.k==3)!=k3||(method!=BASE&&!r.clean)||(method==SHARED&&!r.agree))continue;
        int ctx=method==FIVE?r.c5:method==SEVEN?r.c7:r.c3;if(ctx<0)continue;
        for(int j=0;j<(paired?1:r.k);++j){
            int rank=j;
            int b=int(floor((method==FINE?32.:4.)*r.logaf[j]));
            U key=ctx;
            if(paired){
                rank=r.b[0]<r.b[1]?0:1;
                key=(key*4+min(r.b[0],r.b[1]))*4+max(r.b[0],r.b[1]);
                b=int(floor(2.*(r.logaf[0]+r.logaf[1])));
            }else key=key*4+r.b[j];
            if(method==PARTNER||method==MIRROR||four)key=key*4+r.b[1-j];
            if(method==MIRROR||paired)key=key*8+r.gap;
            if(method>=ERV_ZONE){
                int zone=method==ERV_ZONE?r.zone%8:method==KG_ZONE?(r.zone/8)%4:r.zone/32;
                if(zone>=(method==ERV_ZONE?5:2))continue;
                key=key*8+zone;
            }
            if(method==NEARBY)key=key*512+(r.pos-1)/1000000;
            if(method==SHARED){int py=int(floor(4*r.peer[j]));check(py>=-8191,"Extreme peer AF");key=key*8192-py;}
            if(four){
                // 4 equal log subdivisions per doubling on either side of 0.001.
                int q=int(floor(4*(r.logaf[j]-log2(.001))));
                if(q< -12||q>=12)continue;
                b=q<0?-q-1:q;rank=j+(q>=0?2:0);
            }
            check(b>=-8191&&b<8192,"Extreme AF band");
            key=key*16384+U(8192+b);
            ix.push_back({key,4*i+unsigned(rank)});
        }
    }
    sort(ix.begin(),ix.end());
    Blocks blocks;
    for(size_t u=0;u<ix.size();){
        size_t v=u;Sum h[4];
        while(v<ix.size()&&ix[v].first==ix[u].first){
            unsigned ref=ix[v++].second;auto&r=rows[ref/4];int j=ref%4;
            if(paired)h[j].add(r,1,0);else h[j].add(r,j%r.k);
        }
        const int nr=four?4:k3?3:2;
        if(h[0].n[0]&&h[1].n[0]&&(nr<3||h[2].n[0])&&(nr<4||h[3].n[0])){
            auto&ex=rows[ix[u].second/4];int rank=int(ix[u].second%4)%ex.k;
            int b=int(ix[u].first%16384)-8192;
            int coarse=method==FINE?int(floor(b/8.)):b;
            vector<string> levels;
            if(method>=ERV_ZONE){
                string nm[5]={"outside","ERV1","ERVK","ERVL","ERVL-MaLR"};
                int z=(ix[u].first/16384)%8;
                string tag="zone_"+(method==ERV_ZONE?nm[z]:z?string("inside"):string("outside"));
                levels={tag,tag+(coarse< -40?"_low":"_high")};
            }
            else if(four)levels={b<4?"near_0.001":"far_0.001"};
            else{
                levels={"all",coarse< -40?"lower_AF":"upper_AF"};
                if(method==QC||method==PARTNER||method==MIRROR||k3)levels.push_back(afgroup(coarse));
                if(method==QC||method==PARTNER){
                    string chem=chemistry(ex,rank);
                    int l=ex.c3/16,m=(ex.c3/4)%4,n=ex.c3%4;
                    string cpg=((l==1&&m==2)||(m==1&&n==2))?"CpG":"nonCpG";
                    levels.push_back(cpg);levels.push_back(chem);levels.push_back(chem+(coarse< -40?"_low":"_high"));
                }
                if(method==MIRROR||paired){levels.push_back(bins[ex.gap]);levels.push_back(bins[ex.gap]+(coarse< -40?"_low":"_high"));}
            }
            for(int m=0;m<M;++m){
                if((paired||four||k3)&&m==5)continue;
                long w=h[0].n[m];for(int j=1;j<nr;++j)w=min(w,h[j].n[m]);if(!w)continue;
                auto mean=[&](int j){return h[j].sum[m]/h[j].n[m];};
                for(auto &label:levels){
                    auto add=[&](string name,int a,int b){blocks[{label,name,measures[m],m}].push(mean(a),mean(b),h[a].n[m],h[b].n[m],w,paired);};
                    if(four){
                        add("upper_ALT2_minus_ALT1",3,2);add("lower_ALT2_minus_ALT1",1,0);
                        blocks[{label,"upper_gap_minus_lower_gap",measures[m],m}].push(mean(3)-mean(2),mean(1)-mean(0),w,w,w,false);
                    }else{
                        add(paired?"balanced_within_site":"ALT2_minus_ALT1",1,0);
                        if(k3){add("ALT3_minus_ALT1",2,0);add("ALT3_minus_ALT2",2,1);}
                    }
                }
            }
        }
        u=v;
    }
    for(auto&kv:blocks){
        auto&[label,c,m,num]=kv.first;(void)num;auto&a=kv.second;
        out<<chr<<'\t'<<co<<'\t'<<names[method]<<'\t'<<label<<'\t'<<c<<'\t'<<m<<'\t'<<a.cells<<'\t'<<a.w<<'\t'<<a.na<<'\t'<<a.nb<<'\t'<<a.left<<'\t'<<a.right<<'\t'<<a.num<<'\n';
    }
}
#include "allele3_context.hpp"
#ifndef ALLELE3_READER_ONLY
int main(int argc,char**argv)try{
    if(argc==5&&string(argv[1])=="--index")return ctx::build_index(argv[2],argv[3],argv[4]);
    check(argc==8||argc==9,"Expected chrom, gn, aou, atlas, BED, target, work");chr=argv[1];
    string hqdir=argc==9?argv[8]:""; Track g(argv[2],0,hqdir,argv[7]),a(argv[3],1,hqdir,argv[7]);Atlas z(argv[4]);Mask mask(argv[5]);ifstream dates(argv[6]);
    check(bool(dates),"Missing dated positions file");long nextdate=END;
    auto next=[&](){long p;if(dates>>p)nextdate=p;else nextdate=END;};next();
    string dir=argv[7];ofstream out(dir+"/blocks.tsv"),dated(dir+"/dated.tsv"),q(dir+"/qc.tsv");
    out<<"chrom\tcohort\tdesign\tstratum\tcontrast\tmeasure\tcells\tweight\tn_left\tn_right\tleft_sum\tright_sum\tnumerator\n"<<setprecision(16);
    dated<<"chrom\tpos\tref\tcontext\tmasked\tbase\tPHRED\tsplice_abs\traw\n"<<setprecision(15);
    ctx::Context context(dir,argc==9?string(argv[8]):"");
    vector<Row> rows[2];
    while(min({g.pos,a.pos,nextdate})<END){
        long p=min({g.pos,a.pos,nextdate});
        bool time=nextdate==p;
        if(time)next();
        Site x[2];int j=0;
        for(auto t:{&g,&a}){
            if(t->pos==p){
                if(t->get("alts").find(',')!=string::npos||(g.pos==p&&a.pos==p)||x[0].k)x[j]=t->decode();
                t->next();
            }
            ++j;
        }
        bool both=x[0].k>0&&x[1].k>0&&x[0].a[0].b==x[1].a[0].b&&min(x[0].a[0].af,x[1].a[0].af)>=.0001;
        if(!time&&!both&&(x[0].k<2||x[0].tie)&&(x[1].k<2||x[1].tie))continue;
        string ctx;auto line=z.locate(p,ctx);Scores score;
        if(!line||ctx[3]=='N'||!score.parse(*line)){qc["no_complete_triad"]++;continue;}
        bool masked=mask.hit(p);
        if(time){
            for(int b=0;b<4;++b)if(isfinite(score.ph[b])){
                dated<<chr<<'\t'<<p<<'\t'<<ctx[3]<<'\t'<<ctx<<'\t'<<masked<<'\t'<<DNA[b]<<'\t'<<score.ph[b]<<'\t'<<score.sp[b]<<'\t'<<score.raw[b]<<'\n';
            }
            ++qc["dated_complete"];
        }
        if(code(ctx,1)<0){qc["no_trinucleotide"]++;continue;}
        if(!masked)context.visit(int(p),x,score,ctx,code(ctx,1));
        for(int i=0;i<2;++i){
            if(x[i].k<2||x[i].tie)continue;
            if(x[i].ref!=id(ctx[3])){qc[cohorts[i]+"_REF_conflict"]++;continue;}
            auto &r=rows[i].emplace_back(make_row(int(p),ctx,x[i],x[1-i],score,masked));
            r.zone=context.zone;
            qc[cohorts[i]+"_scored_K"+to_string(r.k)]++;
            if(r.clean)qc[cohorts[i]+"_clean_K"+to_string(r.k)]++;
        }
    }
    context.finish();g.subset.close();a.subset.close();check(bool(g.subset)&&bool(a.subset),"Subgroup output truncated");
    check(qc["gnomad_ALL"]>0&&qc["allofus_ALL"]>0&&!rows[0].empty()&&!rows[1].empty(),"No matching multi-ALT records");
    for(int i=0;i<2;++i){
        for(int meth=BASE;meth<=YGB_ZONE;++meth)process(Design(meth),rows[i],out,cohorts[i]);
        vector<Row>().swap(rows[i]);
    }
    q<<"chrom\tmetric\tvalue\n";for(auto&r:qc)q<<chr<<'\t'<<r.first<<'\t'<<r.second<<'\n';
    q.close();dated.close();out.close();check(bool(q)&&bool(dated)&&bool(out),"Cannot finish chromosome outputs");
    return 0;
}catch(exception&e){cerr<<chr<<": "<<e.what()<<'\n';return 2;}

#endif
