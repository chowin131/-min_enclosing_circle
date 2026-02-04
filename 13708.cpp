#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <random>
#include <chrono>
using namespace std;
const double EPS=1e-9;

//점 구조체
struct point{
    double x,y;
};

//원 구조체
struct cir{
    point center;
    double radius;
};

//두 점 사이 거리의 제곱
double dist_sq(const point& a,const point& b){
    return(a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y);
}

//--- 원 생성 함수들 ---
cir circle_from_zero(){
    return{{0,0},0};
}

cir circle_from_one(const point& p1){
    return{p1,0};
}

cir circle_from_two(const point& p1,const point& p2){
    point center={(p1.x+p2.x)/2.0,(p1.y+p2.y)/2.0};
    double radius=sqrt(dist_sq(p1,p2))/2.0;
    return{center,radius};
}

cir circle_from_three(const point& p1,const point& p2,const point& p3){
    double D=2.0*((p1.x*(p2.y-p3.y))+(p2.x*(p3.y-p1.y))+(p3.x*(p1.y-p2.y)));
    if(abs(D)<EPS){
        double d12=dist_sq(p1,p2),d13=dist_sq(p1,p3),d23=dist_sq(p2,p3);
        if(d12>=d13&&d12>=d23)return circle_from_two(p1,p2);
        if(d13>=d12&&d13>=d23)return circle_from_two(p1,p3);
        return circle_from_two(p2,p3);
    }
    double p1_sq=p1.x*p1.x+p1.y*p1.y;
    double p2_sq=p2.x*p2.x+p2.y*p2.y;
    double p3_sq=p3.x*p3.x+p3.y*p3.y;
    
    double centerX=(p1_sq*(p2.y-p3.y)+p2_sq*(p3.y-p1.y)+p3_sq*(p1.y-p2.y))/D;
    double centerY=(p1_sq*(p3.x-p2.x)+p2_sq*(p1.x-p3.x)+p3_sq*(p2.x-p1.x))/D;
    
    point center={centerX,centerY};
    double radius=sqrt(dist_sq(p1,center));
    
    return{center,radius};
}

//--- 웰츨 알고리즘 재귀 함수 ---
cir welzl(const vector<point>& P,vector<point> R,int n){
    if(n==0||R.size()==3){
        if(R.empty())return circle_from_zero();
        if(R.size()==1)return circle_from_one(R[0]);
        if(R.size()==2)return circle_from_two(R[0],R[1]);
        return circle_from_three(R[0],R[1],R[2]);
    }

    point p=P[n-1];
    cir mec=welzl(P,R,n-1);

    if(dist_sq(p,mec.center)<mec.radius*mec.radius+EPS)
        return mec;

    R.push_back(p);
    return welzl(P,R,n-1);
}


int main(){
    ios::sync_with_stdio(0),cin.tie(0),cout.tie(0);
    int N;
    cin>>N;
    vector<point> points(N);
    for(int i=0;i<N;i++)
        cin>>points[i].x>>points[i].y;
    
    unsigned seed=chrono::system_clock::now().time_since_epoch().count();
    shuffle(points.begin(),points.end(),default_random_engine(seed));
    
    cir result=welzl(points,{},N);
    
    cout<<fixed;
    cout.precision(2);
    cout<<2*result.radius<<"\n";

    return 0;
}