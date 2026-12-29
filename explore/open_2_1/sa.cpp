// weighted-row local search for min hitting set (NuMVC-like): args file n target seed secs
#include <bits/stdc++.h>
using namespace std; int main(int c,char**v){ int n=atoi(v[2]),target=atoi(v[3]);mt19937 r(atoi(v[4]));double secs=atof(v[5]);int minp=c>6?atoi(v[6]):0;
 ifstream f(v[1]);string s;vector<vector<int>>R;while(getline(f,s)){istringstream i(s);vector<int>a;int x;while(i>>x)a.push_back(x);R.push_back(a);}
 int m=R.size();vector<vector<int>>I(n);for(int i=0;i<m;i++)for(int x:R[i])I[x].push_back(i);
 vector<long>w(m,1),d(n,0);vector<int>cnt(m,0),in(n,0);vector<long>t(n,0);vector<int>un,ps(m,-1);
 auto addu=[&](int e){ps[e]=un.size();un.push_back(e);};auto rem=[&](int e){int p=ps[e];un[p]=un.back();ps[un[p]]=p;un.pop_back();ps[e]=-1;};
 for(int e=0;e<m;e++){addu(e);for(int x:R[e])d[x]+=1;}
 int sz=0; auto ins=[&](int x){in[x]=1;sz++;d[x]=-d[x];for(int e:I[x]){cnt[e]++;if(cnt[e]==1){rem(e);for(int y:R[e])if(y!=x)d[y]-=w[e];}else if(cnt[e]==2){for(int y:R[e])if(y!=x&&in[y])d[y]+=w[e];}}};
 auto del=[&](int x){in[x]=0;sz--;d[x]=-d[x];for(int e:I[x]){cnt[e]--;if(cnt[e]==0){addu(e);for(int y:R[e])if(y!=x)d[y]+=w[e];}else if(cnt[e]==1){for(int y:R[e])if(y!=x&&in[y])d[y]-=w[e];}}};
 while(!un.empty()){long b=-1;int bx=0,k=0;for(int x=0;x<n;x++)if(!in[x]){if(d[x]>b){b=d[x];bx=x;k=1;}else if(d[x]==b&&r()%++k==0)bx=x;}ins(bx);}
 int best=1e9;auto t0=chrono::steady_clock::now();long it=0;int tabu=-1; size_t bu=1e9;
 while(1){ if(un.empty()){best=sz;cerr<<best<<" "<<it<<endl;ofstream o(string("best_")+v[4]+".txt");for(int x=0;x<n;x++)if(in[x])o<<x<<" ";o<<endl;if(best<=target)break;
   long b=LONG_MIN;int bx=0;for(int x=0;x<n;x++)if(in[x]&&d[x]>b){b=d[x];bx=x;}del(bx);bu=1e9;continue;}
  it++; if(it%1000==0&&chrono::duration<double>(chrono::steady_clock::now()-t0).count()>secs)break;
  long b=LONG_MIN;int bx=-1;for(int x=0;x<n;x++)if(in[x]&&x!=tabu){if(d[x]>b||(d[x]==b&&t[x]<t[bx])){b=d[x];bx=x;}} del(bx);t[bx]=it;
  int e=un[r()%un.size()];b=LONG_MIN;int y=-1;for(int x:R[e])if(x!=bx&&(d[x]>b||(d[x]==b&&t[x]<t[y]))){b=d[x];y=x;}ins(y);t[y]=it;tabu=y;
  for(int e:un){w[e]++;for(int x:R[e])d[x]++;} if(un.size()<bu)bu=un.size();
 } printf("best %d iters %ld minuncovered(at best-1) %zu\n",best,it,bu);}
