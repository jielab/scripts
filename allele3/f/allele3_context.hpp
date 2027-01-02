// Included from rank_gradient.cpp. All coordinates pos=1 based, BED0 half-open.
#include <unordered_map>

namespace ctx {
using namespace std;
const string family[]={"unlabelled","ERV1","ERVK","ERVL","ERVL-MaLR","1kg","ygb"};
struct HQ {int pos;bool valid;};
string ident(const string&c,const string&key,const string&r,const string&a){
    return c+":"+key+":"+r+":"+a;
}
struct Marker{int pos,pos37,idx;char ref,alt;};
int build_index(string hq,string pv,string dir){
    unordered_map<string,HQ> orig;
    map<string,vector<Marker>> out;
    long n=0,nsnv=0,ids=0,na=0,idx=0,amb=0;
    for(int i=0;i<=1;++i){
        Reader f(i?pv:hq);string l;map<string,int> cols;
        while(f.line(l)){
            if(l.empty()||l.rfind("##",0)==0)continue;
            auto row=split(l,'\t');
            if(cols.empty()){
                if(row[0]=="#CHROM")row[0]="CHROM";
                for(int j=0;j<int(row.size());++j)cols[row[j]]=j;
                for(auto k:{"CHROM","POS","ID","REF","ALT"})check(cols.count(k),"HQ/PVAR fields");
                continue;
            }
            auto value=[&](string k){return row.at(cols.at(k));};
            string c=canonical(value("CHROM")),r=value("REF"),a=value("ALT"),s=value("ID");
            if(i)++idx;
            if(cols.count("FILTER")&&value("FILTER")!="."&&value("FILTER")!="PASS")continue;
            if(c.size()<4||c.size()>5||!isdigit(c[3])||stoi(c.substr(3))<1||stoi(c.substr(3))>22||c!="chr"+to_string(stoi(c.substr(3))))continue;
            if(!i)++n;
            if(!base(r)||!base(a)||r==a)continue;
            if(!i)++nsnv;
            if(s=="."||s.empty()){if(!i)++na;continue;}
            int pos=stoi(value("POS"));if(pos<=0)continue;
            string key=ident(c,s,r,a);
            if(!i){
                auto v=orig.emplace(key,HQ{pos,true});
                if(!v.second){v.first->second.valid=false;++amb;}
            }else{
                auto it=orig.find(key);if(it==orig.end()||!it->second.valid)continue;
                out[c].push_back({pos,it->second.pos,int(idx-1),r[0],a[0]});
            }
        }
        check(!cols.empty(),"Missing HQ/PVAR header");
    }
    for(int i=1;i<=22;++i){
        string c="chr"+to_string(i);
        ofstream f(dir+"/"+c+".hq");auto&v=out[c];
        sort(v.begin(),v.end(),[](auto&a,auto&b){return tie(a.pos,a.ref,a.alt)<tie(b.pos,b.ref,b.alt);});
        for(size_t j=0;j<v.size();){
            size_t h=j+1;auto&r=v[j];
            while(h<v.size()&&tie(v[h].pos,v[h].ref,v[h].alt)==tie(r.pos,r.ref,r.alt))++h;
            if(h==j+1){f<<r.pos<<'\t'<<r.pos37<<'\t'<<r.ref<<'\t'<<r.alt<<'\t'<<r.idx<<'\n';++ids;}else ++amb;
            j=h;
        }
        f.close();check(bool(f),"HQ write failed");
    }
    cout<<n<<' '<<nsnv<<' '<<ids<<' '<<idx<<' '<<na<<' '<<amb<<'\n';
    check(ids>0,"No lifted HQ records with unique identity");return 0;
}
struct Cnt{
    long n=0;double a[6]={};
    void add(array<double,6> x){++n;for(int i=0;i<6;i++)a[i]+=x[i];}
};
struct Acc{
    long w=0,cells=0,n1=0,n0=0;double l=0,r=0;
    void record(const Cnt&a,const Cnt&b,int k,long wt){
        if(!wt)return;
        ++cells;w+=wt;n1+=a.n;n0+=b.n;l+=wt*a.a[k]/a.n;r+=wt*b.a[k]/b.n;
    }
};
using Key=tuple<string,string,string>;
struct Strat{Cnt f[5],tr[4];};
struct Context{
    map<Key,Acc> ans;
    unordered_map<U,Strat> site;
    // 7 = high retention, 8 = reduced retention, both passing the same callability criteria.
    unordered_map<U,array<Cnt,2>> stability;
    unordered_map<U,array<Cnt,2>> any_erv;
    unordered_map<U,array<Cnt,3>> balance[2];
    unordered_map<U,array<Cnt,2>> choice;
    vector<pair<int,int>> bed[9];size_t cursor[9]={};
    vector<Marker> targets;size_t mk=0;int tile=-1;
    int zone=0;bool erv=false,ibd[2]={};ofstream panel,os;
    Context(string dir,string jobs):panel(dir+"/history.tsv"),os(dir+"/context.tsv"){
        panel<<"chrom\tpos\tref\tbase\tk\trank\tAF\tpeer_AF\tpeer_rank\ttri\tPHRED\terv\tkg\tygb\tidx\n"<<setprecision(16);
        os<<"chrom\tdesign\tcomparison\tmeasurement\tcells\tweight\tn_left\tn_right\tleft_sum\tright_sum\n"<<setprecision(16);
        if(jobs.empty())return;
        ifstream reg(jobs+"/"+chr+".reg");int a,b,k;
        while(reg>>a>>b>>k){
            check(a>=0&&a<b&&k>=1&&k<=8,"Bad region");bed[k].push_back({a,b});
            if(k<=4)erv=true;else if(k<=6)ibd[k-5]=true;
        }
        for(auto&v:bed)sort(v.begin(),v.end());
        ifstream h(jobs+"/"+chr+".hq");Marker t;
        while(h>>t.pos>>t.pos37>>t.ref>>t.alt>>t.idx)targets.push_back(t);
    }
    bool hit(int p,int k){
        auto&v=bed[k];auto&i=cursor[k];
        while(i<v.size()&&v[i].second<p)++i;
        return i<v.size()&&v[i].first<p;
    }
    const string occ[6]={"same_extra_1e4","two_same_extras_1e4","same_extra_1e3","gnomad_extra_1e4","allofus_extra_1e4","same_extra_positive"};
    void reduce(bool last=false){
        for(auto&kv:site){
            auto&d=kv.second;
            for(int m=0;m<6;++m){
                if(erv){
                    for(int i=1;i<=4;++i)if(d.f[0].n&&d.f[i].n)ans[{"region",family[i]+"_vs_outside",occ[m]}].record(d.f[i],d.f[0],m,min(d.f[0].n,d.f[i].n));
                    for(int i:{1,2})for(int j:{3,4})if(d.f[i].n&&d.f[j].n)ans[{"family",family[i]+"_vs_"+family[j],occ[m]}].record(d.f[i],d.f[j],m,min(d.f[i].n,d.f[j].n));
                }
                for(int j=0;j<2;++j)if(ibd[j]){
                    auto&x=d.tr[2*j];auto&y=d.tr[2*j+1];
                    if(x.n&&y.n)ans[{"tract",family[5+j]+"_inside_vs_outside",occ[m]}].record(y,x,m,min(y.n,x.n));
                }
            }
        }
        site.clear();
        auto compare=[&](auto& cells,string label){
            for(auto &kv:cells){
                auto &l=kv.second[1], &r=kv.second[0];
                if(l.n&&r.n)for(int m=0;m<6;++m)
                    ans[{"herv",label,occ[m]}].record(l,r,m,min(l.n,r.n));
            }
            cells.clear();
        };
        compare(stability,"reduced_vs_high_retention");
        compare(any_erv,"any_ERV_vs_outside");
        for(int i=0;i<2;++i){
            for(auto&kv:balance[i]){
                auto&b=kv.second;
                long w=min({b[0].n,b[1].n,b[2].n});if(!w)continue;
                for(int j:{0,2})for(int m=0;m<6;++m)
                    ans[{"balance_"+cohorts[i],j?"middle_vs_right":"middle_vs_left",occ[m]}].record(b[1],b[j],m,w);
            }
            balance[i].clear();
        }
        // Candidate pair and score bins held fixed. Does changing which candidate
        // is closer to A change how often the higher-scoring candidate is observed?
        if(!last)return;
        for(auto&kv:choice){
            auto&x=kv.second[1];auto&y=kv.second[0];long w=min(x.n,y.n);
            if(w)for(int m=0;m<5;++m)ans[{"affinity","higher_is_closer_vs_lower_is_closer",
                array<string,5>{"higher_observed","higher_PHRED","lower_PHRED","A_PHRED","log2_A_AF"}[m]}].record(x,y,m,w);
        }
        choice.clear();
    }
    void visit(int p,Site x[],Scores&s,string ctx,int tri){
        int f=0;
        for(int k=1;k<=4;++k)if(hit(p,k))f=f? -1:k;
        int h=hit(p,5),y=hit(p,6);
        zone=(erv?(f<0?5:f):6)+8*(ibd[0]?h:2)+32*(ibd[1]?y:2);
        if((p-1)/1000000!=tile){reduce();tile=(p-1)/1000000;}
        auto&g=x[0];auto&a=x[1];
        bool ok0=g.clean&&!g.tie&&g.k>=1&&g.ref==id(ctx[3]);
        bool ok1=a.clean&&!a.tie&&a.k>=1&&a.ref==id(ctx[3]);
        if(ok0&&g.k>=2){
            while(mk<targets.size()&&targets[mk].pos<p)++mk;
            for(size_t k=mk;k<targets.size()&&targets[k].pos==p;++k){
                auto&t=targets[k];if(t.ref!=ctx[3])continue;
                for(int i=0;i<g.k;++i)if(DNA[g.a[i].b]==t.alt){
                    int peer=-1;
                    if(ok1)for(int j=0;j<a.k;++j)if(g.a[i].b==a.a[j].b)peer=j;
                    panel<<chr<<'\t'<<p<<'\t'<<t.ref<<'\t'<<t.alt<<'\t'<<g.k<<'\t'<<i+1<<'\t'<<g.a[i].af<<'\t'<<(peer<0?NAN:a.a[peer].af)<<'\t'<<peer+1<<'\t'<<ctx.substr(2,3)<<'\t'<<s.ph[g.a[i].b]<<'\t'<<(erv?(f<0?"overlap":family[f]):"NA")<<'\t'<<(ibd[0]?h:-1)<<'\t'<<(ibd[1]?y:-1)<<'\t'<<t.idx<<'\n';
                }
            }
        }
        if(!ok0||!ok1||g.a[0].b!=a.a[0].b||min(g.a[0].af,a.a[0].af)<.0001)return;
        ++qc["joint_anchors"];int same=0,strict=0,any=0;
        for(int i=1;i<g.k;++i)for(int j=1;j<a.k;++j)if(g.a[i].b==a.a[j].b){
            ++any;double lo=min(g.a[i].af,a.a[j].af);same+=lo>=.0001;strict+=lo>=.001;
        }
        array<double,6> outcome={double(same>0),double(same==2),double(strict>0),double(g.k>=2&&g.a[1].af>=.0001),double(a.k>=2&&a.a[1].af>=.0001),double(any>0)};
        int b=g.a[0].b;U chem=tri*4+b;
        auto band=[](double v){return int(ceil(-2*log2(v)));};
        U key=(chem*32+band(g.a[0].af))*32+band(a.a[0].af);
#ifdef ALLELE3_READER_ONLY
        if(erv&&f>=0){
            any_erv[key][f>0].add(outcome);
            bool stable=hit(p,7), reduced=hit(p,8);
            if(f>0 && stable!=reduced)stability[5*key+f][reduced].add(outcome);
        }
#endif
        if(erv||ibd[0]||ibd[1]){
            auto&d=site[key];if(erv&&f>=0)d.f[f].add(outcome);
            if(ibd[0])d.tr[h].add(outcome);
            if(ibd[1])d.tr[2+y].add(outcome);
        }
        for(int i=0;i<2;++i){
            double v=x[i].a[0].af;
            if(v>=.2&&v<.8)balance[i][chem][v<.4?0:v<.6?1:2].add(outcome);
        }
        if(g.k==2&&a.k==2&&same==1){
            int o=g.a[1].b,u=6-g.ref-b-o;double l=s.ph[o],r=s.ph[u],q=s.ph[b];
            if(!isfinite(l)||!isfinite(r)||!isfinite(q)||l==r||abs(q-l)==abs(q-r))return;
            int high=l>r?o:u;double heavy=max(l,r),light=min(l,r);
            if(heavy>=60||light<0)return;
            U k=(((key*4+high)*128+int(2*heavy))*128+int(2*light));
            choice[k][abs(q-heavy)<abs(q-light)].add({double(o==high),heavy,light,q,log2(g.a[0].af)});
        }
    }
    void finish(){
        reduce(true);
        for(auto&kv:ans){
            auto&[a,b,c]=kv.first;auto&v=kv.second;
            os<<chr<<'\t'<<a<<'\t'<<b<<'\t'<<c<<'\t'<<v.cells<<'\t'<<v.w<<'\t'<<v.n1<<'\t'<<v.n0<<'\t'<<v.l<<'\t'<<v.r<<'\n';
        }
        os.close();panel.close();check(bool(os)&&bool(panel),"Context files incomplete");
    }
};
}
