#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <queue>
#include <utility>
#include <vector>
using namespace std;
constexpr int W=256, N=W*W,C=128*W+128;
using vec=vector<int>;
int rad(int i){return (i%W-128)*(i%W-128)+(i/W-128)*(i/W-128);}
void examine(int R,int disk,int full,int id,vec pos,vec neg) {
 vec rows,inp,d(N,0),b(N,-1),req(N,0);
 for(int i=-85;i<=85;i++)for(int j=-85;j<=85;j++){
  int k=C+W*i+j;
  if(abs(i)<=50&&abs(j)<=50&&(!disk||rad(k)<=2500))rows.push_back(k);
  if(rad(k)>=R)inp.push_back(k);
 }
 for(int i:rows){d[i]=-1;for(int p:pos)req[i-p]++;}
 vec free;
 for(int j:inp)if(req[j]==0){b[j]=0;free.push_back(j);}
 int h=0,remain=int(rows.size());
 while(remain){
    vec remove;
    for(int j:free)for(int e:neg)if(d[j+e]==-1){d[j+e]=h+1;remove.push_back(j+e);}
    if(remove.empty())break;
    h++; remain-=int(remove.size());
    free.clear();
    for(int i:remove)for(int p:pos)if(--req[i-p]==0&&rad(i-p)>=R){b[i-p]=h;free.push_back(i-p);}
 }
 cout<<id<<' '<<disk<<' '<<R<<' '<<h<<' '<<remain;
 if(remain||!full){cout<<" -1 -1 -1\n"<<flush;return;}
 vector<vec> all(N),pend(2*N);
 vector<int> count(N),height(2*N);
 for(int i:rows){
   for(int p:pos)if(d[i]==b[i-p])all[i-p].push_back(2*i);
   for(int p:neg)if(b[i-p]>=0&&d[i]==1+b[i-p])all[i-p].push_back(2*i+1);
 }
 priority_queue<pair<int,int>> q;
 for(int u:inp){for(int k:all[u])pend[k^1].push_back(u);
  count[u]=int(all[u].size());if(count[u]==1)q.emplace(rad(u),u);}
 int r=1<<20,total=0,H=0;
 while(!q.empty()){
  auto [ru,u]=q.top();q.pop();
  for(int key:all[u])if(!height[key]&&(!count[u]||!height[key^1])){
    r=min(r,ru);total++;
    int depth=1;for(int k:all[u])if(key!=k){if(!height[k^1])abort();depth=max(depth,1+height[k^1]);}
    height[key]=depth;H=max(H,depth);
    for(int t:pend[key])if(--count[t]<=1)q.emplace(rad(t),t);
  }
 }
 cout<<' '<<int(2*rows.size())-total<<' '<<r<<' '<<H<<'\n'<<flush;
}
int main(){int r,m,f,i,np,nn;
 while(cin>>r>>m>>f>>i>>np>>nn){
 vec P(np),Nn(nn);for(int&t:P)cin>>t;for(int&t:Nn)cin>>t;examine(r,m,f,i,P,Nn);}
}
