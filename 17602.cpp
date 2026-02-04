#include <bits/stdc++.h>
#include <random>
#include <chrono>
#define pt point
const long double eps=1e-12L;
const long double eps2=1e-8L;
using namespace std;

struct point{long double x,y;};
struct cir{pt ct; long double r;};

long double ccw(point a,point b,point c){
    point v1={b.x-a.x,b.y-a.y};
    point v2={c.x-a.x,c.y-a.y};
    return v1.x*v2.y-v1.y*v2.x;
}
long double dist(pt a,pt b){
    return (a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y);
}
cir make_cir(const vector<pt>&points){
    if(points.size()==0) return {{0,0},0};
    else if(points.size()==1) return {points[0],0};
    else if(points.size()==2){
        pt c={(points[0].x+points[1].x)/2.0L,(points[0].y+points[1].y)/2.0L};
        return {c,sqrtl(dist(points[0],points[1]))/2.0L};
    }else{
        pt p1=points[0],p2=points[1],p3=points[2];
        long double D=2.0L*((p1.x*(p2.y-p3.y))+(p2.x*(p3.y-p1.y))+(p3.x*(p1.y-p2.y)));
        if(fabsl(D)<eps){
            long double d12=dist(p1,p2),d13=dist(p1,p3),d23=dist(p2,p3);
            if(d12>=d13&&d12>=d23){
                return {{(p1.x+p2.x)/2.0L,(p1.y+p2.y)/2.0L},sqrtl(d12)/2.0L};
            }
            if(d13>=d12&&d13>=d23){
                return {{(p1.x+p3.x)/2.0L,(p1.y+p3.y)/2.0L},sqrtl(d13)/2.0L};
            }
            return {{(p2.x+p3.x)/2.0L,(p2.y+p3.y)/2.0L},sqrtl(d23)/2.0L};
        }
        long double p1_sq=p1.x*p1.x+p1.y*p1.y;
        long double p2_sq=p2.x*p2.x+p2.y*p2.y;
        long double p3_sq=p3.x*p3.x+p3.y*p3.y;
        long double centerX=(p1_sq*(p2.y-p3.y)+p2_sq*(p3.y-p1.y)+p3_sq*(p1.y-p2.y))/D;
        long double centerY=(p1_sq*(p3.x-p2.x)+p2_sq*(p1.x-p3.x)+p3_sq*(p2.x-p1.x))/D;
        pt c={centerX,centerY};
        return {c,sqrtl(dist(p1,c))};
    }
}
cir welzl(vector<pt>&P,vector<pt> R,int remain){
    if(remain==0||R.size()==3) return make_cir(R);
    pt p=P[remain-1];
    cir mec=welzl(P,R,remain-1);
    if(dist(p,mec.ct)<=mec.r*mec.r+eps) return mec;
    R.push_back(p);
    return welzl(P,R,remain-1);
}
int main(){
    cin.tie(0)->ios::sync_with_stdio(0);
    cout<<fixed;
    cout.precision(15);

    int n,R;
    cin>>n>>R;
    vector<point> v(n);
    for(int i=0;i<n;i++) cin>>v[i].x>>v[i].y;

    //볼록껍질
    sort(v.begin(),v.end(),[](point a,point b){if(a.x==b.x) return a.y<b.y; return a.x<b.x;});
    vector<pt> convex;
    for(int i=0;i<(int)v.size();i++){
        while(convex.size()>=2&&ccw(convex[convex.size()-2],convex.back(),v[i])<0) convex.pop_back();
        convex.push_back(v[i]);
    }
    int size=convex.size();
    for(int i=(int)v.size()-2;i>=0;i--){
        while(convex.size()>size&&ccw(convex[convex.size()-2],convex.back(),v[i])<0) convex.pop_back();
        convex.push_back(v[i]);
    }
    if(!convex.empty()) convex.pop_back();
    int convex_size=convex.size();
    
    //무작위화
    unsigned seed=chrono::system_clock::now().time_since_epoch().count();
    shuffle(v.begin(),v.end(),default_random_engine(seed));
    shuffle(convex.begin(),convex.end(),default_random_engine(seed));

    //기본 최소외접원 찾기
    cir default_circle=welzl(convex,{},convex_size);
    vector<pt> outline;
    for(int i=0;i<convex_size;i++){
        long double del=dist(convex[i],default_circle.ct)-default_circle.r*default_circle.r;
        if(del<eps2&&del>-eps2) outline.push_back(convex[i]);
    }
    //최소외접원의 둘레에 있는 애들에 대해서
    int trycase=outline.size();
    long double RR=(long double)R*(long double)R;

    if(default_circle.r<=(long double)R+eps){
        for(int i=0;i<trycase;i++){
            pt del_vector={default_circle.ct.x-outline[i].x,default_circle.ct.y-outline[i].y};
            long double del_len=sqrtl(del_vector.x*del_vector.x+del_vector.y*del_vector.y);
            if(del_len<eps) continue;
            pt new_circle={
                default_circle.ct.x-outline[i].x+(del_vector.x/del_len*(long double)R)+eps,
                default_circle.ct.y-outline[i].y+(del_vector.y/del_len*(long double)R)+eps
            };
            int cnt=0;
            for(int j=0;j<n;j++){
                long double new_dist=dist(new_circle,v[j]);
                if(new_dist>RR+eps) cnt++;
            }
            if(cnt==1){
                cout<<(long long)llround(outline[i].x)<<' '<<(long long)llround(outline[i].y)<<'\n';
                cout<<new_circle.x<<' '<<new_circle.y;
                return 0;
            }
        }
    }
    else{
        
    }
    cout<<-1;
}
