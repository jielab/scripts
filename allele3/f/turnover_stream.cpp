// Evaluate the same two bases in four population summaries. Limit the ancient
// target list to GRCh38 positions known to have multiple records or alternatives.
#define main previous_atlas_entry
#include "avi_stream.cpp"
#undef main
#include "../../0f/allele_frequency.hpp"
#include <limits>
#include <array>
#include <set>
#include <tuple>
#include <unordered_set>
#include <string_view>
using namespace std;
constexpr long END=numeric_limits<long>::max();
using Str=string_view;
using Keys=tuple<string,int,double,int,int>;
map<Keys,long> cells;
map<string,long> audit;
set<string> bad={"REF_conflict","filtered_record_at_site","mixed_or_duplicate_ALT_record","conflicting_ALT_summary",
    "conflicting_or_invalid_ALT_summary","invalid_AC_AN_AF","ALT_AC_sum_exceeds_AN"};
bool snv(const string&b){return b.size()==1 && string("ACGT").find(b)!=string::npos;}
struct Pair {
    string key; // REF followed by the two positive ALTs, in alphabetical order
    array<double,2> f={0,0};
    array<long,2> ac={0,0},an={0,0};
    bool valid() const{return !key.empty();}
    double low() const{return min(f[0],f[1]);}
    long mac() const{return min(ac[0],ac[1]);}
    int order(double fold=1.) const {
        if(!valid()||f[0]==f[1])return 0;
        if(max(f[0],f[1])<fold*low())return 0;
        return f[0]>f[1]?1:-1;
    }
};
struct Group {
    long pos=END;
    array<Pair,4> p; // ALL, NFE or EUR, AFR, EAS
};
bool missing(const string&x){return x.empty()||x=="."||x=="NA"||x=="None"||x=="nan";}
struct Summary {
    Reader reader;
    string chr,pop,buf;
    int flag=-1;
    bool gn;
    long pending=END,prior=0;
    int idx=-1;
    Group cur;
    Summary(const string &file,string c,bool g):reader(file),chr(c),pop(g?"NFE":"EUR"),gn(g){
        string h;if(!reader.line(h))throw runtime_error("Empty population shard");
        auto col=split(h,'\t');
        const vector<string> expected={"chrom","pos","ref","population","alts","alt_afs","alt_acs","alt_ans"};
        if(col.size()<8 || !equal(expected.begin(),expected.end(),col.begin()))throw runtime_error("Unexpected step-3 shard header");
        auto j=find(col.begin(),col.end(),"flags");if(j!=col.end())flag=j-col.begin();
        advance();next();
    }
    void advance(){
        pending=END;
        while(reader.line(buf)){
            // Avoid tokenizing long annotation columns of single-ALT sites.
            size_t a=buf.find('\t'),b=buf.find('\t',a+1),c=buf.find('\t',b+1),d=buf.find('\t',c+1);
            if(d==string::npos||d+4>=buf.size())throw runtime_error("Truncated step-3 row");
            if(buf[d+2]!=',')continue;
            Str name(buf.data()+c+1,d-c-1);
            idx=name=="ALL"?0:name==pop?1:name=="AFR"?2:name=="EAS"?3:-1;
            if(idx<0)continue;
            if(canonical(buf.substr(0,a))!=chr)throw runtime_error("Incorrect shard chromosome");
            pending=stol(buf.substr(a+1,b-a-1));
            if(pending<prior||pending<=0)throw runtime_error("Unsorted population summaries");
            prior=pending;return;
        }
    }
    Pair decode(){
        size_t end=0;
        for(int i=0;i<=max(7,flag);++i){auto j=buf.find('\t',end);if(j==string::npos){end=buf.size();break;}end=j+1;}
        auto fields=split(buf.substr(0,end),'\t');
        if(flag>=0)for(auto &s:split(fields.at(flag),';'))if(bad.count(s))return {};
        auto ref=fields.at(2);if(!snv(ref))return {};
        auto alt=split(fields[4],','),v=split(fields.at(gn?6:5),','),an=split(fields.at(7),',');
        if(alt.size()!=v.size()||(gn&&an.size()!=v.size()))throw runtime_error("Misaligned AC/AN/AF");
        Pair q;int count=0;string bases;
        for(size_t i=0;i<v.size();++i){
            if(!snv(alt[i])||alt[i]==ref||bases.find(alt[i])!=string::npos||missing(v[i])||(gn&&missing(an[i])))return {};
            bases+=alt[i];
            long cc=gn?allele_frequency::integer_count(v[i]):0,n=gn?allele_frequency::integer_count(an[i]):0;
            double f=gn?allele_frequency::count_af(cc,n):stod(v[i]);
            if(!allele_frequency::valid(f))return {};
            if(!f)continue;
            if(count==2)return {};
            q.key+=alt[i];q.f[count]=f;q.ac[count]=cc;q.an[count]=n;++count;
        }
        if(count!=2||q.f[0]+q.f[1]>1.000001)return {};
        if(q.key[1]<q.key[0]){
            swap(q.key[0],q.key[1]);swap(q.f[0],q.f[1]);swap(q.ac[0],q.ac[1]);swap(q.an[0],q.an[1]);
        }
        q.key=ref+q.key;return q;
    }
    void next(){
        while(pending!=END){
            Group item;item.pos=pending;unsigned mask=0;
            do {
                if(mask&(1u<<idx))throw runtime_error("Duplicate population for a position");
                mask|=1u<<idx;item.p[idx]=decode();advance();
            }while(item.pos==pending);
            if(!item.p[0].valid())continue;
            for(int j=1;j<=3;++j)if(item.p[j].key!=item.p[0].key)item.p[j]={};
            cur=move(item);return;
        }
        cur=Group{};
    }
};
int reversal(const Pair&u,const Pair&v,double fold){
    int sign=u.order(fold);
    return sign!=0&&v.order(fold)==-sign?sign:0;
}
int main(int argc,char**argv){
 try{
    if(argc!=6&&argc!=7)throw runtime_error("Expected chrom gnomad allofus position-list output-directory");
    string chr=canonical(argv[1]),dir=argv[5];
    ifstream list(argv[4]);if(!list)throw runtime_error("No panel candidate list");
    unordered_set<long> wanted;long pos;
    while(list>>pos)wanted.insert(pos);
    if(!list.eof())throw runtime_error("Unreadable candidate position");
    audit["PVAR_candidate_positions"]=wanted.size();
    Summary g(argv[2],chr,true),a(argv[3],chr,false);
    ofstream modern;
    if(argc==7){
        modern.open(argv[6]);
        modern<<"chrom\tpos\tpeer\tkey\tgE1\tgE2\tgP1\tgP2\taE1\taE2\taP1\taP2\n"<<setprecision(16);
    }
    ofstream out(dir+"/eligible.tsv"),stats(dir+"/cells.tsv"),qc(dir+"/qc.tsv");
    out<<"chrom\tpos\tref\tb1\tac1\tan1\tb2\tac2\tan2\tshared\tlocal_order\tNFE_gap\tEUR_gap\tAFR_g_gap\tAFR_a_gap\n"<<setprecision(15);
    while(g.cur.pos!=END){
        auto &x=g.cur.p;
        while(a.cur.pos<g.cur.pos)a.next();
        auto &y=a.cur.p;
        bool match=g.cur.pos==a.cur.pos&&x[0].key==y[0].key;
        const string &key=x[0].key;
        audit["gnomad_positive_K2"]++;
        if(match){
            audit["shared_positive_K2"]++;
            // Both catalogues must measure both bases in both groups, using the same REF.
            for(int j=2;j<=3;++j){
                if(!x[1].valid()||!x[j].valid()||!y[1].valid()||!y[j].valid())continue;
                for(auto cut:{.0001,.001,.01}){
                    if(min({x[1].low(),x[j].low(),y[1].low(),y[j].low()})<cut || min(x[1].mac(),x[j].mac())<5)continue;
                    if(argc==7&&cut==.0001){
                        modern<<chr<<'\t'<<g.cur.pos<<'\t'<<(j==2?"AFR":"EAS")<<'\t'<<key;
                        for(const auto* r:{&x[1],&x[j],&y[1],&y[j]})modern<<'\t'<<r->f[0]<<'\t'<<r->f[1];
                        modern<<'\n';
                    }
                    for(int fold:{1,2}){
                        int b=reversal(x[1],x[j],fold),c=reversal(y[1],y[j],fold);
                        // A tie, or a subthreshold fold difference, is measured but is not a reversal.
                        string band=x[0].low()<.001?"rare":x[0].low()<.01?"low":"common";
                        ++cells[{(j==2?"AFR":"EAS")+string("_")+key+"_"+band,fold,cut,b,c}];
                    }
                }
            }
        }
        if(wanted.count(g.cur.pos)&&x[0].order()&&x[0].mac()>=5){
            int i=x[0].order()==1?0:1,h=1-i;
            bool shared=match&&y[0].order()==x[0].order();
            bool local=shared&&x[1].valid()&&y[1].valid()&&x[1].mac()>=5&&x[1].low()>=.001&&y[1].low()>=.001
                       &&x[1].order()==x[0].order()&&y[1].order()==x[0].order();
            out<<chr<<'\t'<<g.cur.pos<<'\t'<<key[0];
            for(auto j:{i,h})out<<'\t'<<key[j+1]<<'\t'<<x[0].ac[j]<<'\t'<<x[0].an[j];
            out<<'\t'<<shared<<'\t'<<local;
            for(auto *v:{&x[1],&y[1],&x[2],&y[2]}){
                out<<'\t';if(v->valid()&&((v==&x[1]||v==&x[2])||match))out<<(v->f[h]-v->f[i]);else out<<"NA";
            }
            out<<'\n';audit["PVAR_and_gnomad_K2"]++;
        }
        g.next();
    }
    stats<<"chrom\tcell\tfold\tcut\tgnomad\tallofus\tn\n";
    for(auto &t:cells){auto &[k,f,v,l,r]=t.first;stats<<chr<<'\t'<<k<<'\t'<<f<<'\t'<<v<<'\t'<<l<<'\t'<<r<<'\t'<<t.second<<'\n';}
    qc<<"chrom\tmetric\tn\n";for(auto& v:audit)qc<<chr<<'\t'<<v.first<<'\t'<<v.second<<'\n';
    if(argc==7){modern.close();if(!modern)throw runtime_error("Modern contrast write failed");}
    out.close();stats.close();qc.close();if(!out||!stats||!qc)throw runtime_error("Turnover write failed");
    return 0;
 }catch(exception &e){cerr<<"turnover: "<<e.what()<<"\n";return 1;}
}
