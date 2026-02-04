#include <bits/stdc++.h>
#include <random>
#include <chrono>
#define pt point
const long double eps=1e-12L;
const long double eps2=1e-8L;
using namespace std;

struct point{long double x,y;int idx;};
struct cir{pt ct; long double r;};
struct cir_and_points{cir result; vector<pt>&points;};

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
cir_and_points welzl(vector<pt>&P,vector<pt> R,int remain){
    if(remain==0||R.size()==3) return {make_cir(R),R};
    pt p=P[remain-1];
    cir_and_points mec=welzl(P,R,remain-1);
    if(dist(p,mec.result.ct)<=mec.result.r*mec.result.r+eps) return mec;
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
    for(int i=0;i<n;i++) cin>>v[i].x>>v[i].y,v[i].idx=i;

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
    auto [default_circle,make_points]=welzl(convex,{},convex_size);//기본 최소외접원과 만들때 사용된 점들(둘레의 점과는 약간 다름)
    vector<pt> outline;
    for(int i=0;i<convex_size;i++){
        long double del=dist(convex[i],default_circle.ct)-default_circle.r*default_circle.r;
        if(del<eps2&&del>-eps2) outline.push_back(convex[i]);
    }
    //최소외접원의 둘레에 있는 애들에 대해서
    int outline_point=outline.size();
    long double RR=(long double)R*(long double)R;//문제에서 준 R, RR은 제곱
    if(outline_point<=3){
        for(int del_idx=0;del_idx<outline_point;del_idx++){
            //지울 점 하나를 찾아서 그 점 빼고 최소외접원을 만들어서 살짝 밀어보기
            vector<point> new_points=v;
            point target=outline[del_idx];
            new_points.erase(new_points.begin()+outline[del_idx].idx);
            cir new_cir=welzl(new_points,{},n-1).result;
            if(new_cir.r>R){
                continue;
            }
            //이제 주인공이 없는 방향으로 계속 밀어보기+반지름 키우기
            ///여기서부터 수정!!
            long double dist_val = sqrtl(dist(target, new_cir.ct));
            if (dist_val > R + eps) { // target과 new_cir.ct 사이의 거리가 R보다 크면 안전함
                cout << (long long)target.x << " " << (long long)target.y << "\n";
                cout << new_cir.ct.x << " " << new_cir.ct.y << "\n";
                return 0;
            }

            // target과 new_cir.ct가 너무 가까우면 밀어도 소용없음
            if (dist_val < eps) continue;

            // new_cir.ct를 target의 반대 방향으로 R-new_cir.r 만큼 밀기
            long double move_dist = R - new_cir.r;
            pt final_center = {
                new_cir.ct.x + move_dist * (new_cir.ct.x - target.x) / dist_val,
                new_cir.ct.y + move_dist * (new_cir.ct.y - target.y) / dist_val
            };

            if (dist(target, final_center) > RR - eps) {
                cout << (long long)target.x << " " << (long long)target.y << "\n";
                cout << final_center.x << " " << final_center.y << "\n";
                return 0;
            }
            ///여기까지!!!
        }
    }
    else{
        if(R<=default_circle.r){
            cout<<-1;
            return 0;
        }
        else{
            //접하는 상태를 유지하며 반지름을 키우기
            pt target_point;//outline에는 포함되어있지만 make_points에는 포함되어있지 않은 점 찾기
            for(int i=0;i<outline_point;i++){
                int target_idx=outline[i].idx;
                bool ch=0;
                for(int j=0;j<make_points.size();j++){
                    if(target_idx==make_points[j].idx) ch=1;
                }
                if(ch==0){
                    target_point=outline[target_idx];
                    break;
                }
            }
            pt center=default_circle.ct;
            long long cur_r=default_circle.r;
            long double dx=center.x-target_point.x,dy=center.y-target_point.y;
            //이제 접하는 상태 유지하면서 반지름 키우면 됨.
            //그 방향으로 원을 아주 살짝 밀어서 완성하기

            ///여기서부터 수정!!!
            //이제 접하는 상태 유지하면서 반지름 키우면 됨.
            pt target_point = outline[0]; // 아무 점이나 선택
            pt center = default_circle.ct;

            long double dist_val = sqrtl(dist(target_point, center));

            // target_point가 중심과 겹치는 예외적인 경우
            if (dist_val < eps) { 
                // 그냥 R만큼 아무 방향으로나 밀어주면 됨
                cout << (long long)target_point.x << " " << (long long)target_point.y << "\n";
                cout << center.x + R << " " << center.y << "\n";
                return 0;
            }

            // 중심을 target_point -> center 방향으로 R만큼 이동
            pt final_center = {
                target_point.x + R * (center.x - target_point.x) / dist_val,
                target_point.y + R * (center.y - target_point.y) / dist_val
            };

            //그 방향으로 원을 아주 살짝 밀어서 완성하기
            cout << (long long)target_point.x << " " << (long long)target_point.y << "\n";
            cout << final_center.x << " " << final_center.y << "\n";
            return 0;
            ///여기까지!!!

        }
    }
    cout<<-1;
}