#include<bits/stdc++.h>
using namespace std;
#define eps 1e-9
struct pt{ double x,y; };
struct cir{ pt ct; double r; };
double dist2(pt a,pt b){ return (a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y); }
cir make_cir(const vector<pt>&points){
    pt p1=points[0],p2=points[1],p3=points[2];
    double D=2.0*((p1.x*(p2.y-p3.y))+(p2.x*(p3.y-p1.y))+(p3.x*(p1.y-p2.y)));
    if(abs(D)<eps){
        double d12=dist2(p1,p2),d13=dist2(p1,p3),d23=dist2(p2,p3);
        if(d12>=d13&&d12>=d23) return {(p1.x+p2.x)/2.0,(p1.y+p2.y)/2.0,sqrt(dist2(p1,p2))/2.0};
        if(d13>=d12&&d13>=d23) return {(p1.x+p3.x)/2.0,(p1.y+p3.y)/2.0,sqrt(dist2(p1,p3))/2.0};
        return {(p2.x+p3.x)/2.0,(p2.y+p3.y)/2.0,sqrt(dist2(p2,p3))/2.0};
    }
    double p1_sq=p1.x*p1.x+p1.y*p1.y,p2_sq=p2.x*p2.x+p2.y*p2.y,p3_sq=p3.x*p3.x+p3.y*p3.y;
    double centerX=(p1_sq*(p2.y-p3.y)+p2_sq*(p3.y-p1.y)+p3_sq*(p1.y-p2.y))/D;
    double centerY=(p1_sq*(p3.x-p2.x)+p2_sq*(p1.x-p3.x)+p3_sq*(p2.x-p1.x))/D;
    
    return{{centerX,centerY},sqrt(dist2(p1,{centerX,centerY}))};
}
int main(){
    ios::sync_with_stdio(0),cin.tie(0),cout.tie(0);
    int n,m,result=0;
    cin>>n;
    vector<pt> P(n);
    for(int i=0;i<n;i++) cin>>P[i].x>>P[i].y;
    cin>>m;
    vector<pt> W(m);
    for(int i=0;i<m;i++) cin>>W[i].x>>W[i].y;
    for(int i=0;i<n-2;i++){
        for(int j=i+1;j<n-1;j++){
            for(int k=j+1;k<n;k++){
                int cnt=0;
                cir C=make_cir({P[i],P[j],P[k]});
                for(int t=0;t<m;t++)
                    if(dist2(C.ct,W[t])<=C.r*C.r+eps)
                        cnt++;
                result=max(result,cnt);
            }
        }
    }
    cout<<result;
}