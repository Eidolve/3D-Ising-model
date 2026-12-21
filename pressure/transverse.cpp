// Zero-field gains and a 25-site cylindrical pressure bound. See Transverse.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using Array = std::vector<double>;

// At h=0 every amplitude is spin-flip symmetric. Keep the half with
// the most significant bit zero. Its other half is its reversal.
void propagate(Array& x, int n, double w) {
    const int size = int(x.size());
    for (int step = 1; step < size; step *= 2) {
        for (int j = 0; j < size; j += 2*step) {
            for (int i = j; i < j+step; ++i) {
                double a = x[i], b = x[i+step];
                x[i] = a+w*b;
                x[i+step] = b+w*a;
            }
        }
    }
    if (size == (1 << n)) return; // Small external strip uses all states.
    for (int i = 0; i < size/2; ++i) {
        double a = x[i], b = x[size-1-i];
        x[i] = a+w*b;
        x[size-1-i] = b+w*a;
    }
}

struct Bonds {
    double power[51] = {1.0};
    explicit Bonds(double w) {
        for (int k = 1; k <= 50; ++k) power[k] = power[k-1]*w;
    }
    // Six exterior rows attached to a face. The first longitudinal
    // bond may be absent on the side of the insertion still to come.
    Array face(int n, bool first) const {
        Array x(1 << n, 1.0);
        int mask = (1 << (n-1)) - (first ? 1 : 2);
        for (int j = 0; j < 6; ++j) {
            for (int s = 0; s < (1 << n); ++s)
                x[s] *= power[__builtin_popcount((s^(s>>1))&mask)];
            propagate(x,n,power[1]);
            double peak = *std::max_element(x.begin(),x.end());
            for (double& t : x) t /= peak;
        }
        return x;
    }

    // Last gain relative to the all-aligned factor exp(K).
    double insertion() const {
        constexpr int a=6, b=4, n=a*b, size=1<<(n-1);
        auto bottom=face(a,true), full=face(b,true), open=face(b,false);
        Array left(size), right(size), middle(size);
        int across=0;
        for (int i=0; i<n; ++i) if (i%a<a-1) across |= 1<<i;
        const int top=(1<<a)-1, old=(1<<(n-a))-(1<<a);
        for (int s=0; s<size; ++s) {
            int vertical=s^(s>>a), l=0, r=0;
            for (int j=0; j<b; ++j) {
                l |= ((s>>(j*a)) & 1) << j;
                r |= ((s>>(j*a+a-1)) & 1) << j;
            }
            int base=__builtin_popcount((s^(s>>1))&across)
                    +__builtin_popcount(vertical&old);
            double common=power[base]*bottom[s>>(n-a)];
            left[s]=common*power[__builtin_popcount(vertical&top)]*full[l]*full[r];
            right[s]=common*open[l]*open[r];
            middle[s]=common*power[__builtin_popcount(vertical&7)]*full[l]*open[r];
        }
        auto half = [&](const Array& weights) {
            Array x=weights;
            for (int j=1; j<=8; ++j) {
                propagate(x,n,power[1]);
                if (j<8) for (int s=0; s<size; ++s) x[s] *= weights[s];
            }
            return x;
        };
        auto x=half(left);
        auto y=half(right);
        for (int s=0; s<size; ++s) {
            x[s] *= y[s]*middle[s];
            y[s] = x[s]*power[((s^(s>>a))>>3)&1];
        }
        for (int step=size/2; step>0; step/=2)
            for (int i=0; i<step; ++i) {
                x[i] += x[i+step];
                y[i] += y[i+step];
            }
        return y[0]/x[0];
    }

    // x+7y mod 25 has kernel spanned by (4,3),(-3,4).
    double tilted() const {
        constexpr int n=25, size=1<<(n-1), mask=(1<<n)-1;
        Array d(size);
        for (unsigned s=0; s<size; ++s) {
            unsigned east=((s>>1)|(s<<24))&mask;
            unsigned north=((s>>7)|(s<<18))&mask;
            d[s]=power[__builtin_popcount(s^east)+__builtin_popcount(s^north)];
        }
        Array x=d, y(size);
        double upper=0.0;
        for (int j=1; j<=50; ++j) {
            y=x;
            propagate(y,n,power[1]);
            for (int i=0; i<size; ++i) y[i]*=d[i];
            if (j%10==0) {
                double lower=1e100;
                upper=0;
                for (int i=0; i<size; ++i) {
                    if (!(x[i]>1e-100 && x[i]<1e100)) throw std::range_error("trial vector");
                    double ratio=y[i]/x[i];
                    lower=std::min(lower,ratio);
                    upper=std::max(upper,ratio);
                }
                if (j==50 || upper <= lower*(1+1e-11)) break;
            }
            double peak=*std::max_element(y.begin(),y.end());
            for (double& t : y) t/=peak;
            x.swap(y);
        }
        return upper;
    }
};

int main(int argc, char** argv) {
    if (argc!=2) return 1;
    const double w=std::strtod(argv[1],nullptr);
    if (!(w>=0.36 && w<=0.83)) return 1;
    const Bonds B(w);
    std::cout << std::setprecision(17) << B.insertion() << " " << B.tilted() << "\n";
}
