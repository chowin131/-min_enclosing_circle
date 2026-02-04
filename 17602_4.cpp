#include <bits/stdc++.h>
#include <iomanip>
#include <random>
#include <chrono>
using namespace std;
using i128=__int128;
using f128=__float128;
ostream& operator<<(ostream& os,f128 val){
    os<<(long double)val;
    return os;
}
struct Pt{
    f128 x,y;
    int ix;
};
struct Circle{
    f128 x,y,r;
    vector<int> support;
    bool valid;
    Circle():x(0),y(0),r(-1),valid(false){}
};
static inline f128 dist2xy(f128 x,f128 y,const Pt&p){
    f128 dx=x-p.x;
    f128 dy=y-p.y;
    return dx*dx+dy*dy;
}
static inline bool inCircle(const Circle&c,const Pt&p){
    if(!c.valid)
        return false;
    f128 d2=dist2xy(c.x,c.y,p);
    f128 tol=1e-12L*max((f128)1.0,(f128)fabsl(c.r));
    return d2<=c.r*c.r+tol*tol;
}
static Circle circleFrom1(const Pt&a){
    Circle c;
    c.x=a.x;c.y=a.y;c.r=0;
    c.valid=true;c.support={a.ix};
    return c;
}
static Circle circleFrom2(const Pt&a,const Pt&b){
    Circle c;
    c.x=(a.x+b.x)/2.0;c.y=(a.y+b.y)/2.0;
    c.r=hypotl(a.x-c.x,a.y-c.y);
    c.valid=true;c.support={a.ix,b.ix};
    return c;
}
static Circle circleFrom3(const Pt&a,const Pt&b,const Pt&c){
    f128 D=2.0*(a.x*(b.y-c.y)+b.x*(c.y-a.y)+c.x*(a.y-b.y));
    Circle cc;
    if(fabsl(D)<1e-30L){
        cc.valid=false;
        return cc;
    }
    f128 a2=a.x*a.x+a.y*a.y,b2=b.x*b.x+b.y*b.y,c2=c.x*c.x+c.y*c.y;
    f128 ux=(a2*(b.y-c.y)+b2*(c.y-a.y)+c2*(a.y-b.y))/D;
    f128 uy=(a2*(c.x-b.x)+b2*(a.x-c.x)+c2*(b.x-a.x))/D;
    cc.x=ux;cc.y=uy;cc.r=hypotl(ux-a.x,uy-a.y);
    cc.valid=true;cc.support={a.ix,b.ix,c.ix};
    return cc;
}

//Welzl 알고리즘
static Circle mec(vector<Pt> pts){
    static mt19937_64 rng(chrono::steady_clock::now().time_since_epoch().count());
    shuffle(pts.begin(),pts.end(),rng);
    Circle c;
    for(int i=0;i<(int)pts.size();++i){
        if(c.valid&&inCircle(c,pts[i])) continue;
        c=circleFrom1(pts[i]);
        for(int j=0;j<i;++j){
            if(inCircle(c,pts[j])) continue;
            c=circleFrom2(pts[i],pts[j]);
            for(int k=0;k<j;++k){
                if(inCircle(c,pts[k])) continue;
                Circle t=circleFrom3(pts[i],pts[j],pts[k]);
                if(!t.valid){
                    Circle best;best.valid=false;best.r=1e18;
                    Circle c1=circleFrom2(pts[i],pts[j]);
                    Circle c2=circleFrom2(pts[i],pts[k]);
                    Circle c3=circleFrom2(pts[j],pts[k]);
                    if(inCircle(c1,pts[k])&&c1.r<best.r) best=c1;
                    if(inCircle(c2,pts[j])&&c2.r<best.r) best=c2;
                    if(inCircle(c3,pts[i])&&c3.r<best.r) best=c3;
                    c=best;
                }else c=t;
            }
        }
    }
    return c;
}

int main(){
    ios::sync_with_stdio(0),cin.tie(0),cout.tie(0);
    int n;
    long long r_ll;
    cin>>n>>r_ll;
    f128 r=(f128)r_ll;
    vector<long long> xi(n),yi(n);
    vector<Pt> P(n);
    for(int i=0;i<n;++i){
        cin>>xi[i]>>yi[i];
        P[i]=Pt{(f128)xi[i],(f128)yi[i],i};
    }
    if(n<=1){
        cout<<-1<<"\n";
        return 0;
    }
    Circle all=mec(P);
    f128 r_sq=r*r;
    f128 eps=1e-12L;
    if(all.r*all.r < r_sq-eps){
        Pt target;
        for(const auto& p : P) {
            if (p.ix == all.support[0]) {
                target = p;
                break;
            }
        }
        
        f128 dx = all.x - target.x;
        f128 dy = all.y - target.y;
        f128 d = hypotl(dx, dy);

        f128 move_dist = r - all.r;
        f128 cx = all.x;
        f128 cy = all.y;
        if(d > eps) {
            cx += move_dist * (dx / d);
            cy += move_dist * (dy / d);
        }

        cout<<xi[target.ix]<<' '<<yi[target.ix]<<"\n";
        cout<<fixed<<setprecision(20)<<(long double)cx<<' '<<(long double)cy<<"\n";
        return 0;
    }
    else{
        vector<int> cand=all.support;
        sort(cand.begin(),cand.end());
        cand.erase(unique(cand.begin(),cand.end()),cand.end());

        if(cand.empty()){
            cout<<-1<<"\n";
            return 0;
        }
        
        for(int sIdx:cand){
            vector<Pt> Q;
            Q.reserve(n-1);
            for(int i=0;i<n;++i)
                if(i!=sIdx)
                    Q.push_back(P[i]);
            
            Circle C=mec(Q);
            f128 R_new=C.r;

            if(R_new-r > eps*max((f128)1.0,(f128)fabsl(r)))
                continue;
            
            Pt S{(f128)xi[sIdx],(f128)yi[sIdx],sIdx};
            f128 dx=C.x-S.x;
            f128 dy=C.y-S.y;
            f128 d=hypotl(dx,dy);

            if(!(d-R_new > eps))
                continue;

            f128 move_dist=max((f128)0.0,(f128)(r-R_new));
            f128 cx=C.x;
            f128 cy=C.y;
            
            if(d>eps){
                cx+=move_dist*(dx/d);
                cy+=move_dist*(dy/d);
            }

            cout<<xi[sIdx]<<' '<<yi[sIdx]<<"\n";
            cout<<fixed<<setprecision(20)<<(long double)cx<<' '<<(long double)cy<<"\n";
            return 0;
        }
    }
    
    cout<<-1<<"\n";
    return 0;
}