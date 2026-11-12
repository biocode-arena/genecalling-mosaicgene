#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
struct Contig {string name, s, rev; int bin;};
struct ORF {int ci, dir, a, b, frame; vector<int> starts; bool partial, open;};
int base(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}}
string reversecomp(const string &s){string r; r.reserve(s.size()); for(auto it=s.rbegin();it!=s.rend();++it){char c=*it; r+=c=='A'?'T':c=='C'?'G':c=='G'?'C':c=='T'?'A':'N';}return r;}
bool start(const string &s,int p){return p+2<(int)s.size() && (s[p]=='A'||s[p]=='G'||s[p]=='T') && s[p+1]=='T' && s[p+2]=='G';}
bool stop(const string &s,int p,int code){return p+2<(int)s.size() && s[p]=='T' && ((s[p+1]=='A'&&s[p+2]=='A')||(s[p+1]=='A'&&s[p+2]=='G'&&code!=2)||(s[p+1]=='G'&&s[p+2]=='A'&&code!=1));}
vector<ORF> findorfs(const vector<Contig> &cs,int code){vector<ORF> out;for(int ci=0;ci<(int)cs.size();ci++)for(int d=0;d<2;d++){const string &s=d?cs[ci].rev:cs[ci].s;int n=s.size();for(int f=0;f<3;f++){int begin=f;vector<int> starts;for(int p=f;p+2<n;p+=3){bool invalid=base(s[p])<0||base(s[p+1])<0||base(s[p+2])<0;if(invalid||stop(s,p,code)){if(!invalid){bool partial=begin==f; vector<int> ss=starts;if(partial)ss.insert(ss.begin(),f); if(!ss.empty()&&p+3-ss.front()>=90)out.push_back({ci,d,ss.front(),p+3,f,move(ss),partial,false});}begin=p+3; starts.clear();}else if(start(s,p))starts.push_back(p);} int end=f+((n-f)/3)*3; bool partial=begin==f; if(partial)starts.insert(starts.begin(),f); if(!starts.empty() && end-starts.front()>=90)out.push_back({ci,d,starts.front(),end,f,move(starts),partial,true});}}return out;}
int hex(const string&s,int p){int x=0;for(int k=0;k<6;k++){int b=base(s[p+k]);if(b<0)return -1;x=(x<<2)|b;}return x;}
struct Model{array<double,4096> w{};};
struct Gene{int ci,d,a,b;double score;bool open=false;};
int left(const Gene&g,int n){return g.d?n-g.b:g.a;}
int right(const Gene&g,int n){return g.d?n-g.a:g.b;}
vector<Gene> greedy(vector<Gene> g,const vector<Contig>&cs,int overlap){sort(g.begin(),g.end(),[](auto&a,auto&b){return a.score>b.score;});vector<vector<pair<int,int>>> used(cs.size());vector<Gene> res;for(auto &x:g){int n=cs[x.ci].s.size(), l=left(x,n),r=right(x,n);bool ok=true;for(auto &p:used[x.ci])if(min(r,p.second)-max(l,p.first)>overlap){ok=false;break;}if(ok){used[x.ci].push_back({l,r});res.push_back(x);}}return res;}
double coverage(const vector<ORF>&os,const vector<Contig>&cs){vector<Gene> gs;for(auto&o:os)if(o.b-o.a>=180)gs.push_back({o.ci,o.dir,o.a,o.b,(double)(o.b-o.a)});auto chosen=greedy(move(gs),cs,45);double sum=0;for(auto&g:chosen)sum+=g.b-g.a;return sum;}
double crossing_fraction(const vector<ORF>&os,const vector<Contig>&cs,const string &cod){
    vector<Gene> gs;
    for(const auto &o:os) if(o.b-o.a>=330) gs.push_back({o.ci,o.dir,o.a,o.b,double(o.b-o.a),o.open});
    auto selected=greedy(move(gs),cs,45);
    int crossed=0;
    for(const auto &g:selected){
        const string &s=g.d?cs[g.ci].rev:cs[g.ci].s;
        for(int p=g.a+120;p+120<g.b;p+=3) if(s.compare(p,3,cod)==0){crossed++;break;}
    }
    return selected.empty()?0.0:double(crossed)/selected.size();
}
int main(int argc,char**argv){if(argc<3)return 1;ifstream in(argv[1]);if(!in){cerr<<"cannot open input\n";return 1;}vector<Contig> cs;string line;while(getline(in,line)){if(!line.empty()&&line[0]=='>'){istringstream ss(line.substr(1));string name;ss>>name;cs.push_back({name,"","",0});}else if(!cs.empty())for(char c:line)if(!isspace((unsigned char)c))cs.back().s+=toupper((unsigned char)c);}size_t total=0;for(auto &c:cs){c.rev=reversecomp(c.s);total+=c.s.size();int gc=0,valid=0;for(char b:c.s){if(base(b)>=0)valid++;if(b=='G'||b=='C')gc++;}c.bin=valid?min(9,max(0,(int)(10.0*gc/valid))):5;}
vector<ORF> stdorfs=findorfs(cs,0), alt1=findorfs(cs,1), alt2=findorfs(cs,2);double cv0=coverage(stdorfs,cs),cv1=coverage(alt1,cs),cv2=coverage(alt2,cs);double gc=0,valid=0;for(const auto &c:cs)for(char b:c.s){if(base(b)>=0){valid++;if(b=='G'||b=='C')gc++;}} gc=valid?gc/valid:0.5;
double cross_threshold=0.08+1.1*max(0.0,gc-0.35);
int code=0;
if(cv1>cv0*1.035 && cv1>cv2*1.03 && (cv1>cv0*1.10 || crossing_fraction(alt1,cs,"TGA")>cross_threshold))code=1;
else if(cv2>cv0*1.035 && cv2>cv1*1.03 && (cv2>cv0*1.10 || crossing_fraction(alt2,cs,"TAG")>cross_threshold))code=2;
double intercept=total<200000?6.0:14.0;
double coding=total<200000?0.6:1.0;
double lengthweight=total<200000?0.3:0.1;
double overlapcost=0.06;
double edgebonus=4.0;
cerr<<"code "<<code<<" coverage "<<cv0<<" "<<cv1<<" "<<cv2<<"\n";vector<ORF> os=code==1?move(alt1):code==2?move(alt2):move(stdorfs);
// Initial training from long, minimally overlapping ORFs.
vector<Gene> seed;for(auto &o:os)if(o.b-o.a>=360)seed.push_back({o.ci,o.dir,o.a,o.b,(double)(o.b-o.a)});seed=greedy(move(seed),cs,45);
array<array<double,4096>,10> pos{}, bg{};array<double,10> ps{},bs{};for(auto &g:seed){auto &c=cs[g.ci];auto&s=g.d?c.rev:c.s;for(int p=g.a+3;p+6<=g.b-3;p+=3){int h=hex(s,p);if(h>=0){pos[c.bin][h]++;ps[c.bin]++;}}}for(auto&c:cs)for(int d=0;d<2;d++){auto&s=d?c.rev:c.s;for(int p=0;p+6<=(int)s.size();p++){int h=hex(s,p);if(h>=0){bg[c.bin][h]++;bs[c.bin]++;}}}
array<Model,10> models;for(int bin=0;bin<10;bin++){array<double,4096>P{},B{};double ptotal=0,btotal=0;for(int j=0;j<10;j++){double w=exp(-0.5*pow((j-bin)/1.0,2));for(int h=0;h<4096;h++){P[h]+=w*pos[j][h];B[h]+=w*bg[j][h];}ptotal+=w*ps[j];btotal+=w*bs[j];}for(int h=0;h<4096;h++){double pb=(B[h]+1)/(btotal+4096);double pp=(P[h]+1000*pb)/(ptotal+1000);models[bin].w[h]=log(pp/pb);}}
vector<Gene> cand;for(auto&o:os){auto &c=cs[o.ci];auto&s=o.dir?c.rev:c.s;auto &m=models[c.bin];double sum=0;int p=o.b-9;int si=(int)o.starts.size()-1;for(;p>=o.a;p-=3){int h=hex(s,p);if(h>=0)sum+=m.w[h];while(si>=0 && o.starts[si]>=p){int st=o.starts[si--];int len=o.b-st;if(len<90)continue;double motif=0;for(int k=max(0,st-20);k+4<=st-3;k++){string sub=s.substr(k,4);if(sub=="AGGA"||sub=="GGAG"||sub=="GAGG")motif=max(motif,1.5);}double sb=st==o.frame&&o.partial?0.3:s.substr(st,3)=="ATG"?1.5:s.substr(st,3)=="GTG"?0.6:0;double score=coding*sum+lengthweight*(len/3.0)-intercept+motif+sb+(c.s.size()<=1500 && (o.open || (o.partial && st==o.frame))?edgebonus:0); if(score>0)cand.push_back({o.ci,o.dir,st,o.b,score,o.open});}}
}
// Weighted interval scheduling, permitting small overlaps with a penalty.
vector<vector<Gene>> grouped(cs.size());for(auto&g:cand)grouped[g.ci].push_back(g);ofstream out(argv[2]);out<<"##gff-version 3\n";long nout=0;for(int ci=0;ci<(int)cs.size();ci++){auto &v=grouped[ci];int n=cs[ci].s.size();sort(v.begin(),v.end(),[&](auto&a,auto&b){int ra=right(a,n),rb=right(b,n);if(ra!=rb)return ra<rb;return left(a,n)<left(b,n);});int m=v.size();vector<int> ends(m),prev(m,-1),bestidx(m+1,-1);vector<double> dp(m+1);for(int i=0;i<m;i++)ends[i]=right(v[i],n);for(int i=0;i<m;i++){int l=left(v[i],n);int j=upper_bound(ends.begin(),ends.begin()+i,l)-ends.begin();double best=dp[j];int bi=j-1;for(int k=j;k<i;k++){int ov=ends[k]-l;if(ov>90)break;int lk=left(v[k],n);if(lk>=l || (v[i].d==v[k].d && ((v[i].d? v[i].b%3:v[i].b%3)==(v[k].b%3))))continue;double val=dp[k+1]-overlapcost*ov;if(val>best){best=val;bi=k;}}double x=best+v[i].score;if(x>dp[i]){dp[i+1]=x;prev[i]=bi;bestidx[i+1]=i;}else{dp[i+1]=dp[i];bestidx[i+1]=bestidx[i];}}int t=bestidx[m];vector<Gene> chosen;while(t>=0){chosen.push_back(v[t]);int q=prev[t]+1;t=q>0?bestidx[q]:-1;}for(auto &g:chosen){if(g.open)continue;out<<cs[ci].name<<"\tcustom\tCDS\t"<<left(g,n)+1<<"\t"<<right(g,n)<<"\t.\t"<<(g.d?'-':'+')<<"\t0\t.\n";nout++;}}
cerr<<"predictions "<<nout<<"\n";return out?0:1;}
