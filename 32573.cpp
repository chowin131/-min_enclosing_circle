#include <bits/stdc++.h>
#define double long double
using namespace std;
struct cir{ double x,y,r; };
int main(){
    cin.tie(0)->ios::sync_with_stdio(0);
    cout<<fixed;
    cout.precision(7);
    int n;
    cin>>n;
    vector<cir> v(n);
    double x=0,y=0;
    for(int i=0;i<n;i++){
        cin>>v[i].x>>v[i].y>>v[i].r;
        x+=v[i].x;
        y+=v[i].y;
    }
    x/=n,y/=n;
    double ratio=0.1;
    for(int t=0;t<30000;t++){
        int idx=0;
        double max_d=0;
        for(int i=0;i<n;i++){
            double dist=sqrt((x-v[i].x)*(x-v[i].x)+(y-v[i].y)*(y-v[i].y))-v[i].r;
            if(max_d<dist){
                idx=i;
                max_d=dist;
            }
        }
        cir& p=v[idx];
        x+=(p.x-x)*ratio;
        y+=(p.y-y)*ratio;
        ratio*=0.999;
    }
    double ans=0;
    for(int i=0;i<n;i++) ans=max(ans,sqrt((x-v[i].x)*(x-v[i].x)+(y-v[i].y)*(y-v[i].y))-v[i].r);
    cout<<ans<<'\n';
}