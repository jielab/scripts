// One chromosome at a time. Only the build step holds a FASTA contig.
// The GWAS pass keeps one cursor per panel. No join by rsID or strand guessing.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
using namespace std;
using View = string_view;
using Fields = vector<View>;
using Counts = map<string,long long>;

static void require(bool ok, const string& msg) { if (!ok) throw runtime_error(msg); }
static string upper(View s) {
    string x(s);
    for (char& c : x) if ('a' <= c && c <= 'z') c -= 32;
    return x;
}
static void split(View s, Fields& fields, size_t limit = 0) {
    fields.clear();
    while (true) {
        size_t end = s.find('\t');
        fields.push_back(s.substr(0,end));
        if (end == View::npos || fields.size() == limit) return;
        s.remove_prefix(end+1);
    }
}
static int col(const Fields& h, View key, bool optional = false) {
    auto p = find(h.begin(),h.end(),key);
    if (p == h.end()) {
        if (optional) return -1;
        throw runtime_error("Missing field " + string(key));
    }
    require(count(h.begin(),h.end(),key) == 1,"Duplicate field " + string(key));
    return p-h.begin();
}
static bool line_in(istream& f, string& s) {
    while (getline(f,s)) {
        if (!s.empty() && s.back() == '\r') s.pop_back();
        if (!s.empty() && s.compare(0,2,"##") != 0) return true;
    }
    require(f.eof() && !f.bad(), "Input read failed");
    return false;
}
static int position(View s) {
    int p;
    auto r = from_chars(s.data(),s.data()+s.size(),p);
    if (r.ec != errc() || r.ptr != s.data()+s.size())
        throw runtime_error("Invalid coordinate: "+string(s));
    return p;
}
static string chrom(View s, bool plink = false) {
    string x=upper(s);
    if (x.compare(0,3,"CHR")==0) x.erase(0,3);
    if (x=="23" || x=="XY" || x=="PAR1" || x=="PAR2" || (plink && x=="25")) return "X";
    if (x=="24") return "Y";
    if (x=="M" || x=="26" || x=="25") return "MT";
    return x;
}
// The GWAS stream and reference FASTA use physical X. RAF files use X and XY.
struct Regions {
    int a,b,c,d;
    explicit Regions(char** v):a(stoi(v[0])),b(stoi(v[1])),c(stoi(v[2])),d(stoi(v[3])){}
    bool par(int pos) const {return (pos>=a && pos<=b) || (pos>=c && pos<=d);}
};
static bool dna(View x) {return !x.empty() && x.find_first_not_of("ACGT")==View::npos;}
static bool missing(View s) {
    return s.empty() || s=="." || upper(s)=="NA" || upper(s)=="NAN" || upper(s)=="NULL";
}
static double number(View s) {
    if (s.empty() || s.size()>64 || s.find_first_not_of("0123456789eE-+.")!=View::npos) return NAN;
    char b[65], *end;
    s.copy(b,s.size()); b[s.size()]=0;
    double val=strtod(b,&end);
    return end==b+s.size() && isfinite(val) ? val : NAN;
}
static string fmt(double n) {
    char s[64];
    snprintf(s,sizeof(s),"%.15g",n);
    return s;
}
static void stats(const string& path, const Counts& qc) {
    ofstream out(path);
    out << "METRIC\tN\n";
    for (const auto& x : qc) out << x.first << '\t' << x.second << '\n';
    out.close(); require(bool(out),"Cannot write " + path);
}
static View info(View s, const string& key) {
    size_t i=0;
    while ((i=s.find(key,i))!=View::npos) {
        if (!i || s[i-1]==';') {
            s.remove_prefix(i+key.size());
            return s.substr(0,s.find(';'));
        }
        i+=key.size();
    }
    return {};
}

// PLINK omits negative positions. Validate row identity even if rsIDs repeat.
// A reversed pair in the count file is fine: its counts still refer to its ALT.
struct Pvar {
    ifstream file;
    string line;
    Fields row;
    int chr,pos,id,ref,alt;
    explicit Pvar(const string& path) {
        if (path=="-") return;
        file.open(path);
        require(file && line_in(file,line),"Missing PVAR header: " + path);
        split(line,row);
        chr=col(row,"#CHROM"); pos=col(row,"POS"); id=col(row,"ID");
        ref=col(row,"REF"); alt=col(row,"ALT");
    }
    bool next() {
        while (line_in(file,line)) {
            split(line,row);
            if (position(row.at(pos))>=0) return true;
        }
        return false;
    }
    int match(const string& ch, View name, View r, View a, int bp, long long rownum) {
        if (!file.is_open()) return bp;
        if (!next() || chrom(row.at(chr),true)!=ch || (!name.empty() && row.at(id)!=name) ||
            !((row.at(ref)==r && row.at(alt)==a) || (row.at(ref)==a && row.at(alt)==r)) ||
            (bp>=0 && position(row.at(pos))!=bp))
            throw runtime_error("Count/PVAR mismatch at data row " + to_string(rownum) +
                                ". Check the build and sample set, or use --recount TRUE");
        return position(row.at(pos));
    }
};
static void extract(char** v) {
    string ch=v[2], tag=v[3], path=v[4], pvar=v[5], qc_path=v[6];
    double min_an=number(v[7]);
    const Regions regions(v+8);
    const string physical=ch=="XY" ? "X" : ch;
    const bool vcf=tag!="-";
    ifstream bases(path,ios::binary|ios::ate);
    require(bases && bases.tellg()>0,"Missing FASTA contig");
    string seq(size_t(bases.tellg()),' ');
    bases.seekg(0); bases.read(seq.data(),seq.size());
    require(bool(bases),"Short read in FASTA contig");
    const string af=tag+"=", an=vcf ? "AN"+tag.substr(2)+"=" : "";
    Counts qc;
    Pvar variants(pvar);
    string line;
    Fields h,d;
    require(line_in(cin,line),"No header");
    split(line,h);
    int c=col(h,"#CHROM"), p=col(h,"POS",!vcf), i=col(h,"ID",p>=0);
    int r=col(h,"REF"),a=col(h,"ALT");
    int f=col(h,vcf?"FILTER":"ALT_CTS"), n=col(h,vcf?"INFO":"OBS_CT");
    require(p>=0 || pvar!="-","Counts without POS need matching PVAR");
    int last=0;
    while (line_in(cin,line)) {
        ++qc["INPUT"];
        split(line,d,vcf?8:0);
        if (chrom(d.at(c),!vcf)!=physical) throw runtime_error("Unexpected chromosome "+string(d.at(c))+" in chr"+ch);
        int bp=p>=0?position(d.at(p)):-1;
        if (!vcf) bp=variants.match(physical,i>=0?d.at(i):View(),d.at(r),d.at(a),bp,qc["INPUT"]);
        if (bp<1 || size_t(bp)>seq.size()) {++qc["INVALID_POSITION"];continue;}
        if (physical=="X" && regions.par(bp)!=(ch=="XY")) {
            if (!vcf) throw runtime_error("Mispartitioned chr"+ch+" count at "+to_string(bp)+". Split X and XY first.");
            ++qc["OTHER_X_PARTITION"];continue;
        }
        if (vcf && bp<last) throw runtime_error("VCF is not position-sorted");
        last=bp;
        string ref=upper(d.at(r)), alt=upper(d.at(a));
        if (!dna(ref) || !dna(alt) || ref==alt) {++qc["NON_BIALLELIC_OR_SYMBOLIC"];continue;}
        if (vcf && d.at(f)!="PASS") {++qc["NON_PASS"];continue;}
        View count=vcf?info(d.at(n),an):d.at(n), value=vcf?info(d.at(n),af):d.at(f);
        if (vcf && (count.empty() || value.empty())) {++qc["TAG_MISSING"];continue;}
        ++qc["TAG_PRESENT"];
        double obs=number(count), z=number(value);
        if (!(obs>=min_an && z>=0 && z<=(vcf?1:obs))) {++qc["LOW_AN_OR_INVALID"];continue;}
        double alt_freq=vcf?z:z/obs;
        auto matches=[&](const string& x){return seq.compare(bp-1,x.size(),x)==0;};
        bool mr=matches(ref), ma=matches(alt);
        if (vcf ? !mr : mr==ma) {++qc[mr?"AMBIGUOUS_PREFIX":"FASTA_MISMATCH"];continue;}
        if (!mr) {swap(ref,alt);alt_freq=1-alt_freq;++qc["SWAPPED"];}
        cout<<ch<<'\t'<<bp<<'\t'<<ref<<'\t'<<alt<<'\t'<<fmt(1-alt_freq)<<'\t'<<count<<'\n';
        ++qc["CANDIDATES"];
    }
    if (variants.file.is_open()) require(!variants.next(),"Extra PVAR rows after last count");
    if (vcf && qc["TAG_MISSING"] && !qc["TAG_PRESENT"])
        throw runtime_error("No PASS records with both "+af+" and "+an);
    stats(qc_path,qc);
}

constexpr int stride=16384;
const string raf_header="#CHROM\tPOS\tREF\tALT\tRAF\tAN";
// Suppress all surviving duplicate positions (including split multiallelics).
static void index_raf(char** v) {
    ofstream raf(v[2]), idx(string(v[2])+".idx");
    raf<<raf_header<<'\n';
    string line,prev;
    int previous=0,last_bin=-1, multiplicity=0;
    long long kept=0,dup=0;
    auto flush=[&]() {
        if (multiplicity!=1) {dup+=multiplicity;return;}
        if (previous/stride!=last_bin) {
            last_bin=previous/stride;idx<<last_bin<<'\t'<<raf.tellp()<<'\n';
        }
        raf<<prev<<'\n';++kept;
    };
    while (line_in(cin,line)) {
        Fields d;split(line,d);
        int p=position(d.at(1));
        if (p<previous) throw runtime_error("Unsorted RAF");
        if (p!=previous) {flush();multiplicity=0;previous=p;prev=line;}
        ++multiplicity;
    }
    flush();
    raf.close();idx.close();
    require(raf && idx,"Failed to write RAF or index");
    stats(v[3],{{"EXPORTED",kept},{"DUPLICATE_POS_ROWS",dup}});
}

struct Panel {
    string name,root,ch,line;
    ifstream in;
    vector<pair<int,long long>> offsets;
    Fields fields;
    int pos=0;
    explicit Panel(string n,string r):name(n),root(r){}
    void open(const string& chr) {
        ch=chr;in.close();in.clear();offsets.clear();pos=0;
        string path=root+"/chr"+ch+".raf";
        in.open(path);
        if (!in) {pos=-1;return;}
        require(line_in(in,line) && line==raf_header,"Invalid RAF: "+path);
        ifstream idx(path+".idx");
        require(bool(idx),"Missing RAF index: "+path);
        int bin; long long off;
        while (idx>>bin>>off) offsets.emplace_back(bin,off);
        require(idx.eof(),"Malformed RAF index");
    }
    double lookup(const string& chr,int bp,const string& ea,const string& nea,Counts& qc) {
        if (ch!=chr) open(chr);
        if (pos<0) return NAN;
        if (bp-pos>2*stride) {
            auto it=lower_bound(offsets.begin(),offsets.end(),make_pair(bp/stride,0LL));
            if (it==offsets.end()) {pos=-1;return NAN;}
            in.seekg(it->second); if(!in) throw runtime_error("RAF seek failed");
        }
        while (pos<bp) {
            if (!line_in(in,line)) {pos=-1;return NAN;}
            split(line,fields);
            pos=position(fields.at(1));
            if (fields.at(0)!=chr) throw runtime_error("RAF chromosome mismatch");
        }
        if (pos!=bp) return NAN;
        double raf=number(fields.at(4));
        if (!(raf>=0 && raf<=1)) throw runtime_error("Invalid RAF value");
        if (ea==fields.at(2) && nea==fields.at(3)) return raf;
        if (ea==fields.at(3) && nea==fields.at(2)) return 1-raf;
        ++qc[name+"_PAIR_MISMATCH"];return NAN;
    }
};

static void fill(int argc,char** v) {
    string prefix=v[2],header=v[5];
    double maxdiff=number(v[3]), margin=number(v[4]);
    vector<Panel> panels;
    const Regions regions(v+6);
    for (int j=10;j<argc;j+=2) panels.emplace_back(upper(v[j]),v[j+1]);
    if (header=="-") require(line_in(cin,header),"Missing GWAS header");
    Fields h,d;split(header,h);
    int c=col(h,"CHR"), p=col(h,"POS"), e=col(h,"EA"), b=col(h,"NEA"), f=col(h,"EAF");
    int m=col(h,"MAF",true), a=col(h,"MINOR_ALLELE",true), r=col(h,"REF_STATUS",true);
    require(col(h,"EAF_STATUS",true)<0,"Input already has EAF annotations. Reformat from raw data.");
    string extra="\tEAF_INPUT";
    for (const auto& x:panels) extra+="\tEAF_"+x.name;
    extra+="\tEAF_STATUS\n";
    ofstream review(prefix+".review.tsv");
    cout<<header<<extra;review<<header<<extra;
    Counts qc;
    int last_chr=0,last_bp=0;
    string line,out;
    while (line_in(cin,line)) {
        ++qc["TOTAL"];split(line,d);
        if (d.size()!=h.size()) throw runtime_error("Malformed GWAS row "+to_string(qc["TOTAL"]));
        string ch=chrom(d[c]),ea=upper(d[e]),nea=upper(d[b]);
        int ci=ch=="X"?23:ch=="Y"?24:ch=="MT"?25:position(ch), bp=position(d[p]);
        if (ci<last_chr || (ci==last_chr && bp<last_bp) || bp<1) throw runtime_error("GWAS not coordinate-sorted");
        last_chr=ci;last_bp=bp;
        if (ch=="X" && regions.par(bp)) ch="XY";
        string raw(d[f]), maf=m<0?"NA":string(d[m]), minor=a<0?"NA":upper(d[a]);
        double orig=number(raw), mf=number(maf);
        bool pair=dna(ea)&&dna(nea)&&ea!=nea;
        bool confirmed=r<0 || d[r]=="EA_IS_REF" || d[r]=="NEA_IS_REF" ||
            d[r]=="PALINDROMIC_EA_IS_REF" || d[r]=="PALINDROMIC_NEA_IS_REF";
        bool pal=pair && ea.size()==nea.size() && equal(ea.begin(),ea.end(),nea.rbegin(),
            [](char x,char y){return (x=='A'&&y=='T')||(x=='T'&&y=='A')||(x=='G'&&y=='C')||(x=='C'&&y=='G');});
        bool known=!missing(raw), valid=orig>=0 && orig<=1;
        int matches=0, vote=0;
        bool close=true, uncertain=false, conflict=false, flip=true, agree=true;
        double lo=1,hi=0;
        string suffix="\t"+raw;
        for (auto& x:panels) {
            double z=pair && confirmed ? x.lookup(ch,bp,ea,nea,qc) : NAN;
            suffix+='\t';
            if (isnan(z)) {suffix+="NA";continue;}
            suffix+=fmt(z);++matches;++qc[x.name+"_MATCHED"];
            lo=min(lo,z);hi=max(hi,z);
            if (valid) {
                double u=abs(z-orig), w=abs(z-(1-orig));
                agree&=u<=maxdiff+1e-12;
                flip&=w<=maxdiff+1e-12 && u>maxdiff+1e-12 && u-w>=margin-1e-12;
                if (u>maxdiff+1e-12) ++qc[x.name+"_INPUT_DISCORDANT"];
            }
            if (mf>=0 && mf<=0.5) {
                double u=abs(z-mf), w=abs(z-(1-mf));
                close&=min(u,w)<=maxdiff+1e-12;
                uncertain|=abs(u-w)<margin-1e-12 || abs(u-w)<1e-12;
                int choice=u<w?1:-1;
                if (vote && vote!=choice) conflict=true;
                vote=choice;
            }
        }
        if (!matches) ++qc["NO_PANEL_MATCH"];
        if (matches>0 && matches<int(panels.size())) ++qc["PARTIAL_COVERAGE"];
        conflict|=hi-lo>maxdiff+1e-12;
        string status,value=known?raw:"NA";
        if (known) {
            if (!valid) {status="INVALID_EAF";value="NA";}
            else if (!pair || !confirmed) status="REPORTED_UNRESOLVED";
            else if (!missing(maf) && (!(mf>=0 && mf<=0.5) || abs(min(orig,1-orig)-mf)>maxdiff+1e-12))
                status="REPORTED_MAF_DISCORDANT";
            else if (!matches) status="REPORTED_NO_MATCH";
            else if (conflict) status="REPORTED_PANEL_CONFLICT";
            else if (pal) status=agree?"REPORTED_PALINDROMIC":"REPORTED_PALINDROMIC_DISCORDANT";
            else if (flip) status="REPORTED_POSSIBLE_FLIP";
            else status=agree?"REPORTED_OK":"REPORTED_DISCORDANT";
        } else if (!pair) status="INVALID_PAIR";
        else if (!confirmed) status="REF_UNRESOLVED";
        else if (missing(maf)) status="NO_MAF";
        else if (!(mf>=0 && mf<=0.5)) status="INVALID_MAF";
        else if (!missing(minor) && minor!=ea && minor!=nea) status="MINOR_MISMATCH";
        else if (mf==0.5) {value=maf;status="MAF_HALF";}
        else if (!missing(minor)) {
            value=minor==ea?maf:fmt(1-mf);
            status=minor==ea?"MINOR_IS_EA":"MINOR_IS_NEA";
            if (matches && (conflict || !close || (vote==1)!=(minor==ea))) status+="_REVIEW";
        } else if (pal) status="PALINDROMIC";
        else if (!matches) status="NO_MATCH";
        else if (conflict) status="PANEL_CONFLICT";
        else if (!close) status="MAF_DISCORDANT";
        else if (uncertain) status="AMBIGUOUS";
        else {value=vote==1?maf:fmt(1-mf);status=vote==1?"INFERRED_MAF":"INFERRED_1_MINUS_MAF";}
        ++qc[status];
        if (!known && value!="NA") ++qc["FILLED"];
        if (value=="NA") ++qc["UNRESOLVED"];
        out=line;
        if (raw!=value) out.replace(d[f].data()-line.data(),raw.size(),value);
        out+=suffix+'\t'+status+'\n';
        cout<<out;
        if (value=="NA" || (known && status!="REPORTED_OK" && status!="REPORTED_NO_MATCH")
            || status.find("_REVIEW")!=string::npos) review<<out;
    }
    review.close();require(bool(review),"EAF review write failed");
    stats(prefix+".tsv",qc);
}
int main(int argc,char** v) {
    ios::sync_with_stdio(false);cin.tie(nullptr);
    try {
        if (argc==12 && string(v[1])=="extract") extract(v);
        else if (argc==4 && string(v[1])=="index") index_raf(v);
        else if (argc>=12 && argc%2==0 && string(v[1])=="fill") fill(argc,v);
        else throw runtime_error("Invalid frequency engine arguments");
        cout.flush();require(bool(cout),"Frequency output failed");
    } catch (const exception& ex) {cerr<<"frequency: "<<ex.what()<<'\n'; return 1;}
}
