/* Optional serial binary64 acceleration for the original dual bisection. */
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif

static double demand(int m, const double *d, const double *p, double a) {
    double q[8];
    for (int j=0;j<m;j++) {
        const double s=d[j]+a;
        q[j]=p[j]/(s*s);
    }
    /* Follow the contiguous binary64 reduction for a row of length 4 to 8. */
    if (m==8)
        return ((q[0]+q[1])+(q[2]+q[3])) + ((q[4]+q[5])+(q[6]+q[7]));
    double total=0.;
    for (int j=0;j<m;j++) total+=q[j];
    return total;
}

API int dual(int cases,int m,const double *d,const double *p,const double *limit,
             double *nu,long long *count) {
    if (cases<1 || m<4 || m>8) return 0;
    for (int i=0;i<cases;i++,d+=m,p+=m) {
        double lo=0.,hi=0.;
        int steps=0;
        const double P=limit[i];
        if (!(P>0.)) return 0;
        for (int j=0;j<m;j++)
            if (!(d[j]>0. && d[j]<1.e100 && p[j]>=0. && p[j]<1.e100)) return 0;
        if (demand(m,d,p,0.)>P) {
            hi=1.;
            while (demand(m,d,p,hi)>P) {
                if (hi>1.e100) return 0;
                hi=hi*2.;
            }
            while (hi-lo>1.e-12*(hi>1.?hi:1.)) {
                double mid=(hi+lo)/2.;
                if (demand(m,d,p,mid)>P) lo=mid;
                else hi=mid;
                if (++steps>400) return 0;
            }
        }
        nu[i]=hi;
        count[i]=steps;
    }
    return 1;
}
