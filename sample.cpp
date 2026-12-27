// Rotational heat kernel simulation with two independent area estimates.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

using Vec = std::array<double,3>;
using RNG = std::mt19937_64;
constexpr double tau = 6.2831853071795864769;
double unif(RNG &r) { return std::generate_canonical<double, 53>(r); }

Vec sphere(RNG &r) {
    double z=2*unif(r)-1, a=tau*unif(r), b=std::sqrt(1-z*z);
    return {b*std::cos(a), b*std::sin(a), z};
}

struct Heat {
    std::vector<double> cumulative;
    double step;
    Heat(double d, int mesh) : cumulative(mesh+1) {
        // Integral of the spherical heat kernel from cosine 1 down to x.
        step=2.0/mesh;
        int last=std::ceil(std::sqrt(45/d));
        std::vector<double> coeff(last+1);
        for (int l=1;l<=last;l++) coeff[l]=std::exp(-d*l*(l+1));
        for (int i=1;i<=mesh;i++) {
            double x=1-step*i, a=1, b=x, v=1-x;
            for (int l=1;l<=last;l++) {
                double c=((2*l+1)*x*b-l*a)/(l+1);
                v+=coeff[l]*(a-c);
                a=b; b=c;
            }
            if (v/2 < cumulative[i-1]-1e-11) throw std::logic_error("CDF");
            cumulative[i]=std::max(cumulative[i-1],std::min(1.0,v/2));
        }
        if (std::abs(cumulative.back()-1)>1e-12) throw std::logic_error("mass");
        cumulative.back()=1;
    }

    Vec next(Vec v, RNG &r) const {
        double p=unif(r);
        auto k=std::upper_bound(cumulative.begin(),cumulative.end(),p)-cumulative.begin();
        double c=1-step*(k-1+(p-cumulative[k-1])/(cumulative[k]-cumulative[k-1]));
        double s=std::sqrt(std::max(0.,1-c*c)), a=tau*unif(r);
        double z=v[2], b=std::hypot(v[0],v[1]);
        double x=b ? v[0]/b : 1, y=b ? v[1]/b : 0;
        double m=c*b+s*z*std::cos(a), n=s*std::sin(a);
        Vec out{x*m-y*n,y*m+x*n,c*z-s*b*std::cos(a)};
        double norm=std::hypot(out[0],out[1],out[2]);
        for (auto &w: out) w/=norm;
        return out;
    }
};

struct Grid {
    int side, w;
    std::vector<int> head, link;
    std::vector<Vec> sites;
    std::array<int,2> left;
    explicit Grid(int m) : side(m), w(m+3), head(w*w*w,-1),
        link(4*m*m), sites(4*m*m) {}

    int cell(Vec x) const {
        int key=0;
        for (double v:x) key=w*key+1+int((v+1)*side/2);
        return key;
    }
    void reset(RNG &r) {
        std::fill(head.begin(),head.end(),-1);
        for (int i=0;i<(int)sites.size();i++) {
            sites[i]=sphere(r);
            int j=cell(sites[i]); link[i]=head[j]; head[j]=i;
        }
        left={2*side*side,2*side*side};
    }
    void hit(Vec x) {
        int j=cell(x);
        for (int a=-1;a<=1;a++) for (int b=-1;b<=1;b++)
        for (int c=-1;c<=1;c++) {
            int *u=&head[j+a*w*w+b*w+c];
            while (*u>=0) {
                int i=*u;
                auto y=sites[i];
                double r=x[0]-y[0], s=x[1]-y[1], t=x[2]-y[2];
                if (r*r+s*s+t*t<=4.0/(side*side)) {
                    left[i%2]--; *u=link[i];
                } else u=&link[i];
            }
        }
    }
};

int main(int argc,char** argv) {
    if (argc!=5) {
        std::cerr << "usage: sample inverse_h kappa paths cdf_grid (0 kappa selects iid)\n";
        return 2;
    }
    int m=std::stoi(argv[1]), paths=std::stoi(argv[3]), mesh=std::stoi(argv[4]);
    double kappa=std::stod(argv[2]);
    if (m<4 || m>160 || m%2 || kappa<0 || paths<1 || mesh<1000) return 2;
    int n=m*m;
    Heat heat(kappa ? kappa/m : 1.0,mesh);
    std::vector<std::array<double,6>> out(paths);
    #pragma omp parallel
    {
        Grid g(m);
        #pragma omp for schedule(static)
        for (int i=0;i<paths;i++) {
            RNG rng(42246001ULL+i*103ULL+m*987654321ULL);
            g.reset(rng);
            Vec x=sphere(rng), sum{0,0,0};
            double lag=0;
            std::vector<bool> oracle(i<2 ? 4*n : 0, true);
            for (int j=0;j<n;j++) {
                if (j) {
                    Vec old=x;
                    x=kappa ? heat.next(x,rng) : sphere(rng);
                    for (int a=0;a<3;a++) lag+=old[a]*x[a];
                }
                g.hit(x);
                for (int a=0;a<3;a++) sum[a]+=x[a];
                if (i<2) {
                    for (int k=0;k<4*n;k++) {
                        auto y=g.sites[k];
                        if (x[0]*y[0]+x[1]*y[1]+x[2]*y[2]>=1-2.0/n) oracle[k]=false;
                    }
                }
                if (j+1==n/2 || j+1==n) {
                    int start=(j+1==n?2:0);
                    if (i<2) {
                        std::array<int,2> check{0,0};
                        for (int k=0;k<4*n;k++) check[k%2]+=oracle[k];
                        if (check!=g.left) std::abort();
                    }
                    for (int a=0;a<2;a++) out[i][start+a]=g.left[a]/(2.0*n);
                }
            }
            for (double v:sum) out[i][4]+=3*kappa*v*v/(n*m);
            out[i][5]=lag/(n-1);
        }
    }
    std::cout << std::setprecision(13);
    for (auto row:out) {
        for (double v:row) std::cout << v << ' ';
        std::cout << '\n';
    }
}
