// GRCh38 bounded-memory merge with sorted GWAS.
// Frequency is always attached to the allele, never to an rsID.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <sstream>
#include <unordered_map>
#include <set>
#include <string>
#include <string_view>
#include <vector>
#include <zlib.h>
#include "../../0f/allele_frequency.hpp"
using namespace std;
using V=string_view;
using Row=vector<V>;
using Counts=map<string,long long>;

static void need(bool ok, const char* why) { if(!ok) throw runtime_error(why); }
static string upper(V v) {
    string s(v);
    for(auto& c:s) if(c>='a' && c<='z') c-=32;
    return s;
}
static void split(V v,Row& r) {
    r.clear();
    while(true) {
        auto j=v.find('\t');
        r.push_back(v.substr(0,j));
        if(j==V::npos) return;
        v.remove_prefix(j+1);
    }
}
static int col(const Row& h,V name,bool optional=false) {
    auto it=find(h.begin(),h.end(),name);
    if(it==h.end()) {
        if(optional) return -1;
        throw runtime_error("Missing column "+string(name));
    }
    need(count(h.begin(),h.end(),name)==1,"Duplicate column");
    return int(it-h.begin());
}
static int integer(V s) {
    int x=0;
    auto r=from_chars(s.data(),s.data()+s.size(),x);
    if(r.ec!=errc()||r.ptr!=s.data()+s.size()) throw runtime_error("Invalid integer "+string(s));
    return x;
}
static string chromosome(V x, bool plink=false) {
    string c=upper(x);
    if(c.compare(0,3,"CHR")==0) c.erase(0,3);
    if(c=="PAR1"||c=="PAR2"||c=="XY"||c=="23"||(plink&&c=="25")) return "X";
    if(c=="24") return "Y";
    if(c=="M"||c=="25"||c=="26") return "MT";
    return c;
}
struct PAR {
    int a,b,c,d;
    explicit PAR(char** x):a(stoi(x[0])),b(stoi(x[1])),c(stoi(x[2])),d(stoi(x[3])){}
    bool contains(int p)const {return (p>=a&&p<=b)||(p>=c&&p<=d);}
};
static bool dna(V s){return !s.empty()&&s.find_first_not_of("ACGT")==V::npos;}
static bool palindrome(V a,V b){
    if(a.size()!=b.size()) return false;
    return equal(a.begin(),a.end(),b.rbegin(),[](char x,char y){
        return (x=='A'&&y=='T')||(x=='T'&&y=='A')||(x=='G'&&y=='C')||(x=='C'&&y=='G');
    });
}
static bool missing(V s){
    if(s.empty()||s=="."||s=="-"||s=="NA")return true;
    if(s.size()>4)return false;
    string u=upper(s);return u=="NA"||u=="N/A"||u=="NAN"||u=="NULL"||u=="#N/A";
}
static double number(V s) {
    if(s.empty()||s.size()>128||s.find_first_not_of("0123456789.eE-+")!=V::npos)return NAN;
    char buf[129],*end;
    s.copy(buf,s.size());buf[s.size()]=0;
    double x=strtod(buf,&end);
    return end==buf+s.size() && isfinite(x)?x:NAN;
}
static void save(const string& path,const Counts& qc) {
    ofstream o(path);
    for(const auto& kv:qc)o<<kv.first<<'\t'<<kv.second<<'\n';
    o.close();need(bool(o),"QC write failed");
}
// Decimal half-up, including probabilities below DBL_MIN. Keep tiny nonzero
// statistics in scientific notation instead of writing a spurious zero SE.
struct Decimal {
    bool neg;
    int exp=0;
    string digits;
    explicit Decimal(V s) {
        neg=s.front()=='-';
        if(neg||s.front()=='+')s.remove_prefix(1);
        auto e=s.find_first_of("eE");
        if(e!=V::npos) {
            auto t=s.substr(e+1);
            if(!t.empty()&&t.front()=='+')t.remove_prefix(1);
            exp=integer(t);s=s.substr(0,e);
            need(exp>=-100000 && exp<=100000,"Extreme decimal exponent");
        }
        auto dot=s.find('.');
        exp+=int(dot==V::npos?s.size():dot)-1;
        for(char c:s)if(c!='.')digits+=c;
        auto first=digits.find_first_not_of('0');
        if(first==string::npos){digits.clear();exp=0;neg=false;return;}
        exp-=int(first);digits.erase(0,first);
    }
    string render(bool prob) {
        if(digits.empty())return "0";
        int n=prob?4:5;
        bool sci=prob ? exp < -4 : (exp < -6 || (exp==-6 && digits[0]<'5'));
        int keep=sci?n+1:exp+n+1;
        if(int(digits.size())>keep) {
            bool up=digits[keep]>='5';
            digits.resize(keep);
            if(up) {
                int i=keep-1;
                while(i>=0&&digits[i]=='9') digits[i--]='0';
                if(i<0){digits="1";++exp;} else ++digits[i];
            }
        }
        while(digits.size()>1 && digits.back()=='0')digits.pop_back();
        string sign=neg?"-":"";
        if(sci){
            if(digits.size()>1)digits.insert(1,".");
            return sign+digits+"e"+(exp<0?"-":"+")+(abs(exp)<10?"0":"")+to_string(abs(exp));
        }
        if(exp<0)return sign+"0."+string(-exp-1,'0')+digits;
        if(exp+1<int(digits.size()))digits.insert(exp+1,".");
        else digits.append(exp+1-digits.size(),'0');
        return sign+digits;
    }
    // Exact decimal complement of an ALT AF in [0,1].
    string complement()const{
        if(digits.empty())return "1";
        if(exp==0)return "0";
        string s=string(-exp-1,'0')+digits;
        while(s.back()=='0')s.pop_back();
        for(char& c:s)c='9'-c+'0';
        ++s.back();
        return "0."+s;
    }
};
static string rounded(V v,bool prob=false) {
    if(!isfinite(number(v)))return string(v);
    return Decimal(v).render(prob);
}
class Reader {
    gzFile f;
    char buf[65536];
public:
    explicit Reader(const string& path):f(gzopen(path.c_str(),"rb")){
        if(!f)throw runtime_error("Cannot open "+path);
        gzbuffer(f,262144);
    }
    ~Reader(){gzclose(f);}
    bool next(string& s) {
        s.clear();
        while(gzgets(f,buf,sizeof(buf))) {
            s+=buf;
            if(s.back()=='\n'){s.pop_back();if(!s.empty()&&s.back()=='\r')s.pop_back();return true;}
        }
        int err;gzerror(f,&err);
        need(gzeof(f)&&(err==Z_OK||err==Z_STREAM_END),"Corrupt gzip input");
        return !s.empty();
    }
};
struct Cursor {
    Reader input;
    string line,current,physical;
    int next=0,pos=0;
    Row row,hit;
    bool duplicate=false;
    Cursor(string path,string c):input(path),physical(c){advance();}
    void advance(){
        while(input.next(line)){
            if(line[0]=='#')continue;
            split(line,row);
            need(row.size()==8&&row[0]==physical&&row[7].substr(0,3)=="AF=","Bad YGB cache");
            next=integer(row[1]);return;
        }
        next=0;
    }
    string query(int bp,V ea,V nea,string& value) {
        if(pos!=bp){
            pos=bp;hit.clear();duplicate=false;
            while(next&&next<bp)advance();
            if(next==bp) {
                current=line;split(current,hit);advance();
                duplicate=next==bp;
            }
        }
        if(hit.empty())return "no_position";
        if(duplicate)return "multiple_records";
        if(hit[4].find(',')!=V::npos)return "multiallelic";
        string a=upper(hit[4]),b=upper(hit[3]);
        bool alt=ea==a&&nea==b,ref=ea==b&&nea==a;
        if(!alt&&!ref)return "pair_mismatch";
        V v=hit[7].substr(3); v=v.substr(0,v.find(';'));
        if(missing(v))return "no_AF";
        double x=number(v);need(allele_frequency::valid(x),"Bad cached AF");
        value=alt?rounded(v):rounded(Decimal(v).complement());
        return alt?"ALT":"REF";
    }
};
// Run-length encoding keeps source labels outside the GWAS schema.
struct Mask {
    gzFile out;
    string prev;
    long long first=0;
    explicit Mask(const string& path):out(path=="-"?nullptr:gzopen(path.c_str(),"wb1")){
        if(path!="-")need(out,"Cannot write source mask");
        if(out)gzputs(out,"FIRST_ROW\tLAST_ROW\tYGB_EA\n");
    }
    void set(long long row,const string& code) {
        if(!out||prev==code)return;
        if(!prev.empty())need(gzprintf(out,"%lld\t%lld\t%s\n",first,row-1,prev.c_str())>0,"Mask write failed");
        prev=code;first=row;
    }
    void close(long long rows) {
        set(rows+1,"");
        if(out)need(gzclose(out)==Z_OK,"Mask close failed");
    }
};
// Use the same sentinel layout as format.py. Check actual coordinates in
// addition to .grch metadata before making any permanent change.
struct Sentinels {
    struct Site{string ch;int p37,p38;};
    unordered_map<string,Site> sites;
    set<string> old,current;
    Sentinels(){
        const char* name=getenv("CHECK_GRCH_SNP_LIST");
        if(!name)return;
        ifstream file(name);
        string line;
        getline(file,line);
        while(getline(file,line)){
            istringstream input(line);
            string id,other,ch;
            int p37,p38;
            if(input>>id>>other>>ch>>p37>>p38 && p37!=p38 && id.substr(0,2)=="rs")
                sites[id]={chromosome(ch),p37,p38};
        }
    }
    void see(V id,const string& ch,int pos){
        if(sites.empty())return;
        auto it=sites.find(string(id));
        if(it==sites.end()||it->second.ch!=ch)return;
        if(pos==it->second.p37)old.insert(it->first);
        if(pos==it->second.p38)current.insert(it->first);
    }
};
static void transform(char** v,const char* prior) {
    // input, stats, mask, cache, chromosomes, round, strand, write, PAR bounds
    Reader src(v[2]);string root=v[5],available=","+string(v[6])+",";
    bool format=string(v[7])=="1", forward=string(v[8])=="forward",write=string(v[9])=="1";
    PAR par(v+10);
    Mask mask(v[4]);
    map<string,unique_ptr<Cursor>> refs;
    unique_ptr<Reader> ranges;
    long long first=0,last=0;
    auto advance_range=[&](){
        string line;
        if(!ranges->next(line)){first=0;return;}
        Row fields;split(line,fields);
        need(fields.size()==3,"Invalid YGB mask");
        auto kind=fields[2];
        need(kind=="REF"||kind=="ALT"||kind=="LIFT_REF"||kind=="LIFT_ALT","Unknown proxy type");
        first=integer(fields[0]);
        need(first>last,"Overlapping YGB mask");
        last=integer(fields[1]);
        need(last>=first,"Invalid YGB mask interval");
    };
    if(prior){
        ranges=make_unique<Reader>(prior);
        string header;
        need(ranges->next(header)&&header=="FIRST_ROW\tLAST_ROW\tYGB_EA","Invalid proxy header");
        advance_range();
    }
    Counts qc;
    string head,line;
    need(src.next(head),"Empty GWAS");
    Row h,r;split(head,h);
    vector<string> labels;
    for(auto k:h)labels.push_back(upper(k));
    h.assign(labels.begin(),labels.end());
    int c=col(h,"CHR"),p=col(h,"POS"),e=col(h,"EA"),b=col(h,"NEA"),f=col(h,"EAF",true);
    bool append=f<0;
    if(append){f=int(h.size());head+="\tEAF";}
    int snp=col(h,"SNP");
    Sentinels builds;
    int beta=col(h,"BETA",true),se=col(h,"SE",true),pv=col(h,"P",true),lp=col(h,"LOG10P",true);
    int status=col(h,"REF_STATUS",true),legacy=col(h,"EAF_STATUS",true);
    qc["added_column"]=append;qc["chr_column"]=c+1;qc["pos_column"]=p+1;
    if(write)cout<<head<<'\n';
    int lastchr=0,lastpos=0;
    long long n=0;
    while(src.next(line)){
        ++n;split(line,r);
        if(r.size()!=h.size())throw runtime_error("GWAS width mismatch at data row "+to_string(n));
        if(append)r.push_back("NA");
        string ch=chromosome(r[c]);
        int ci=ch=="X"?23:ch=="Y"?24:ch=="MT"?25:integer(ch),pos=integer(r[p]);
        need(ci>0&&ci<=25&&pos>0&&ci>=lastchr&&(ci>lastchr||pos>=lastpos),"Unsorted or invalid GWAS coordinates");
        lastpos=pos;lastchr=ci;
        builds.see(r[snp],ch,pos);
        if(ch=="X"&&par.contains(pos))ch="XY";
        string val,code;
        bool replace=first && n>=first;
        if(replace){
            need(!missing(r[f]),"Proxy mask points to missing EAF");
            ++qc["replaced"];
            if(n==last)advance_range();
        }
        bool absent=replace||missing(r[f]);
        if(absent) {
            ++qc["missing_before"];
            string ea=upper(r[e]),nea=upper(r[b]),why;
            if(root=="-")why="disabled";
            else if(!dna(ea)||!dna(nea)||ea==nea)why="invalid_pair";
            else if(status>=0&&r[status]!="EA_IS_REF"&&r[status]!="NEA_IS_REF"&&
                r[status]!="PALINDROMIC_EA_IS_REF"&&r[status]!="PALINDROMIC_NEA_IS_REF")why="unresolved_ref";
            else if(!forward&&palindrome(ea,nea))why="palindromic";
            else if(available.find(","+ch+",")==string::npos)why="no_chromosome";
            else {
                auto& ptr=refs[ch];
                if(!ptr)ptr=make_unique<Cursor>(root+"/chr"+ch+".af.vcf.gz",ch=="XY"?"X":ch);
                why=ptr->query(pos,ea,nea,val);
            }
            ++qc[why];
            if(val.empty()){
                ++qc["remaining"];
                if(replace)val="NA";
            }
            else {
                ++qc["filled"];code=why;
                if(legacy>=0)throw runtime_error("Existing EAF_STATUS conflicts with YGB proxy. Reformat this annotated GWAS from raw.");
                if(val=="0"||val=="1")++qc["proxy_boundary"];
            }
        } else {
            double x=number(r[f]);
            if(!(x>=0&&x<=1))++qc["invalid_existing"];
            else if(format)val=rounded(r[f]);
        }
        mask.set(n,code);
        if(!write)continue;
        string a1,a2,a3,a4;
        bool changed=append;
        auto put=[&](int idx,string& out,bool prob=false){
            if(idx<0)return;
            out=rounded(r[idx],prob);
            if(out!=r[idx]){r[idx]=out;changed=true;}
        };
        if(!val.empty()&&val!=r[f]){
            if(!absent&&val=="1"&&number(r[f])<1)++qc["rounded_to_one"];
            r[f]=val;changed=true;
        }
        if(format){put(beta,a1);put(se,a2);put(pv,a3,true);put(lp,a4);}
        if(changed){
            ++qc["changed_rows"];
            for(size_t i=0;i<r.size();++i){if(i)cout<<'\t';cout<<r[i];}
            cout<<'\n';
        }else cout<<line<<'\n';
    }
    need(!first,"Proxy mask extends beyond GWAS");
    need(n>0,"No GWAS rows");qc["total"]=n;
    qc["hits37"]=builds.old.size();qc["hits38"]=builds.current.size();
    mask.close(n);
    save(v[3],qc);
}
int main(int argc,char** argv){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    try {
        if((argc==14||argc==15)&&string(argv[1])=="transform")transform(argv,argc==15?argv[14]:nullptr);
        else throw runtime_error("Invalid eaf arguments");
        cout.flush();need(bool(cout),"Output write failed");
    }catch(const exception& e){cerr<<"YGB EAF: "<<e.what()<<'\n';return 1;}
}
