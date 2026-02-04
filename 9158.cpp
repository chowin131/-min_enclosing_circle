#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <random>
#include <chrono>
using namespace std;
#define eps 1e-9
#define double long double
struct pt{ double x,y,z; };
struct sphere{ pt ct; double r; };
double dist_sq(pt a,pt b){
    return (a.x-b.x)*(a.x-b.x)+(a.y-b.y)*(a.y-b.y)+(a.z-b.z)*(a.z-b.z);
}
sphere make_sphere(const vector<pt>& R){
    if(R.empty()) return {{0,0,0},0};
    else if(R.size()==1) return {R[0],0};
    else if(R.size()==2){
        pt center={(R[0].x+R[1].x)/2.0,(R[0].y+R[1].y)/2.0,(R[0].z+R[1].z)/2.0};
        double radius=sqrt(dist_sq(R[0],R[1]))/2.0;
        return {center,radius};
    }
    else if(R.size()==3){
        //2점 기반 구 만들어서 나머지 한 점을 포함하는 것들이 있다면 그거 바로 리턴
        sphere s1=make_sphere({R[0],R[1]});
        sphere s2=make_sphere({R[0],R[2]});
        sphere s3=make_sphere({R[1],R[2]});
        if(dist_sq(R[2],s1.ct)<s1.r*s1.r+eps) return s1;
        if(dist_sq(R[1],s2.ct)<s2.r*s2.r+eps) return s2;
        if(dist_sq(R[0],s3.ct)<s3.r*s3.r+eps) return s3;
        //위에 케이스 해당하는 것 없으면 세 점의 외심 중심으로 하는 외접구
        pt p1=R[0],p2=R[1],p3=R[2];
        double a2=dist_sq(p2,p3),b2=dist_sq(p1,p3),c2=dist_sq(p1,p2);
        //외심의 배리센트릭 좌표
        double wa=(a2*(b2+c2-a2)),wb=(b2*(a2+c2-b2)),wc=(c2*(a2+b2-c2));
        double w_sum=wa+wb+wc;
        pt center={(wa*p1.x+wb*p2.x+wc*p3.x)/w_sum, (wa*p1.y+wb*p2.y+wc*p3.y)/w_sum, (wa*p1.z+wb*p2.z+wc*p3.z)/w_sum};
        return {center,sqrt(dist_sq(center,p1))};
    }
    //네 점의 외접구를 계산 -> 크래머의 룰
    sphere s123=make_sphere({R[0],R[1],R[2]});
    sphere s124=make_sphere({R[0],R[1],R[3]});
    sphere s134=make_sphere({R[0],R[2],R[3]});
    sphere s234=make_sphere({R[1],R[2],R[3]});
    if(dist_sq(R[3],s123.ct)<s123.r*s123.r+eps) return s123;
    if(dist_sq(R[2],s124.ct)<s124.r*s124.r+eps) return s124;
    if(dist_sq(R[1],s134.ct)<s134.r*s134.r+eps) return s134;
    if(dist_sq(R[0],s234.ct)<s234.r*s234.r+eps) return s234;
    pt p[4]={R[0],R[1],R[2],R[3]};
    double A[3][3],B[3];
    for(int i=0;i<3;i++){
        A[i][0]=2*(p[i+1].x-p[0].x);
        A[i][1]=2*(p[i+1].y-p[0].y);
        A[i][2]=2*(p[i+1].z-p[0].z);
        B[i]=(p[i+1].x*p[i+1].x-p[0].x*p[0].x) + (p[i+1].y*p[i+1].y-p[0].y*p[0].y) + (p[i+1].z*p[i+1].z-p[0].z*p[0].z);
    }
    double det_A=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1]) - A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0]) + A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
    // 네 점이 한 평면 위에 있는 등 예외 케이스
    if(abs(det_A)<eps){
        sphere best_sphere={{0,0,0},1e18};
        for(int i=0;i<4;i++){
            for(int j=i+1;j<4;j++){
                sphere s=make_sphere({R[i],R[j]});
                bool is_valid=true;
                for(int k=0;k<4;k++){
                    if(dist_sq(R[k],s.ct)>s.r*s.r+eps){
                        is_valid=false;
                        break;
                    }
                }
                if(is_valid&&s.r<best_sphere.r) best_sphere=s;
            }
        }
        for(int i=0;i<4;i++){
            vector<pt> T;
            for(int j=0;j<4;j++) if(i!=j) T.push_back(R[j]);
            sphere s=make_sphere(T);
            bool is_valid=true;
            for(int k=0;k<4;k++){
                if(dist_sq(R[k],s.ct)>s.r*s.r+eps){
                    is_valid=false;
                    break;
                }
            }
            if(is_valid&&s.r<best_sphere.r) best_sphere=s;
        }
        return best_sphere;
    }
    double det_Ax=B[0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1]) - A[0][1]*(B[1]*A[2][2]-A[1][2]*B[2]) + A[0][2]*(B[1]*A[2][1]-A[1][1]*B[2]);
    double det_Ay=A[0][0]*(B[1]*A[2][2]-A[1][2]*B[2]) - B[0]*(A[1][0]*A[2][2]-A[1][2]*A[2][0]) + A[0][2]*(A[1][0]*B[2]-B[1]*A[2][0]);
    double det_Az=A[0][0]*(A[1][1]*B[2]-A[1][2]*B[1]) - A[0][1]*(A[1][0]*B[2]-A[1][2]*B[0]) + A[0][2]*(A[1][0]*B[1]-A[1][1]*B[0]);

    pt center={det_Ax/det_A,det_Ay/det_A,det_Az/det_A};
    return {center,sqrt(dist_sq(center,p[0]))};
}
sphere welzl(vector<pt>& P,vector<pt> R,int remain){
    if(remain==0||R.size()==4)
        return make_sphere(R);

    pt p=P[remain-1];
    sphere mec=welzl(P,R,remain-1);

    if(dist_sq(p,mec.ct)<mec.r*mec.r+eps)
        return mec;

    R.push_back(p);
    return welzl(P,R,remain-1);
}

int main(){
    ios::sync_with_stdio(0),cin.tie(0);
    int n;
    while((cin>>n)&&(n!=0)){
        vector<pt> points(n);
        for(int i=0;i<n;i++)
            cin>>points[i].x>>points[i].y>>points[i].z;
        
        unsigned seed=chrono::system_clock::now().time_since_epoch().count();
        shuffle(points.begin(),points.end(),default_random_engine(seed));

        sphere result=welzl(points,{},n);
        
        cout<<fixed;
        cout.precision(5);
        cout<<result.r<<'\n';
    }
    return 0;
}