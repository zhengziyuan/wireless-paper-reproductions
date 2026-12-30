/* Canonical grid shapes for the two statistical objectives.
 * This is a candidate screen. All translated and centrally inverted sets in
 * the surviving orbits are scored again by exact rational arithmetic.
 * Use GCC or Clang, binary64 round to nearest and no fast-math.
 */
#ifdef _WIN32
#define API __declspec(dllexport)
#else
#define API __attribute__((visibility("default")))
#endif
typedef unsigned long long Count;
typedef double V __attribute__((vector_size(32)));
typedef long long Mask __attribute__((vector_size(32)));
typedef unsigned char Flag;
typedef struct { V r,i; } Z;
typedef struct {
    double *top, *scores;
    int *used, *out;
    int cap;
    Count *counts;
    const V *base, *signal, *eta, *scale;
    Z *work;
} Context;
static inline V splat(double a) { return (V){a,a,a,a}; }
static inline int any(Mask x) { return (x[0]|x[1]|x[2]|x[3])!=0; }
static inline V peak(V x,V y) {
    Mask b=x>y;
    return (V)((b&(Mask)x)|(~b&(Mask)y));
}
static inline Z add(Z a,Z b){return (Z){a.r+b.r,a.i+b.i};}
static inline Z sub(Z a,Z b){return (Z){a.r-b.r,a.i-b.i};}
static inline Z times(Z a,Z b){return (Z){a.r*b.r-a.i*b.i,a.i*b.r+a.r*b.i};}
static inline Z product_h(Z a,Z b){return (Z){a.r*b.r+a.i*b.i,a.i*b.r-a.r*b.i};}
static inline Z mul(Z a,V b){return (Z){a.r*b,a.i*b};}
static inline V norm(Z x){return x.r*x.r+x.i*x.i;}
static inline V real_dot(Z a,Z b){return a.r*b.r+a.i*b.i;}
static inline V threshold(Context *s, int mode){
    const double *p=s->top+4*mode;
    return (V){p[0],p[1],p[2],p[3]}*splat(.99999);
}
static int keep(Context *s,const int *ix,int n,int mode,V score){
    if (!any(score>=threshold(s,mode)))return 1;
    for(int l=0;l<4;l++){
        int t=4*mode+l;
        double a=score[l];
        if(a<s->top[t]*.99999) continue;
        if(a*.99999>s->top[t]) s->used[t]=0;
        if(a>s->top[t])s->top[t]=a;
        int j=s->used[t],k=s->cap*t+j;
        if(j>=s->cap)return 0;
        s->scores[k]=a;
        for(int p=0;p<n;p++)s->out[6*k+p]=ix[p];
        s->used[t]=j+1;
    }
    return 1;
}
static inline int valid(V a){
    return !any(~((a>splat(.999))&(a<splat(1.e40))));
}

static inline int score4(Context *s,const int *ix,const Z *z){
    V a=norm(z[0]), b=norm(z[1]), c=norm(z[2]);
    V m=splat(1.);
    V u=s->scale[0]*a, v=s->scale[1]*b, w=s->scale[2]*c;
    V t=(m+s->signal[0]/(s->base[0]+u+v))*
        (m+s->signal[1]/(s->base[1]+u+w))*
        (m+s->signal[2]/(s->base[2]+v+w));
    if(!valid(t)||!keep(s,ix,4,0,t))return 0;
    V f=splat(100./404.);
    V g=f*f;
    V d=m+g*(f*splat(2.)*real_dot(times(z[0],z[2]),z[1])-a-b-c);
    V y=(m+s->eta[0]*d/(m-g*c))*(m+s->eta[1]*d/(m-g*b))*(m+s->eta[2]*d/(m-g*a));
    return valid(y)&&keep(s,ix,4,1,y);
}

static __attribute__((noinline)) int score6_zf(Context *s,const int *ix,const Z *z){
    /* Unit upper triangular LDL. Only the strict upper part is stored. */
    Z (*a)[5]=(Z (*)[5])(s->work+60);
    Z (*u)[5]=(Z (*)[5])(s->work+85);
    Z (*inv)[5]=(Z (*)[5])(s->work+110);
    V d[5],r[5],one=splat(1.);
    int pair=0;
    for(int i=0;i<5;i++){
        d[i]=one;
        for(int j=i+1;j<5;j++)a[i][j]=mul(z[pair++],splat(100./606.));
    }
    for(int k=0;k<5;k++){
        if(any(~((d[k]>splat(.009))&(d[k]<splat(1.001)))))return 0;
        r[k]=one/d[k];
        for(int i=k+1;i<5;i++){
            u[k][i]=mul(a[k][i],r[k]);
            d[i]-=real_dot(u[k][i],a[k][i]);
            for(int j=i+1;j<5;j++)
                a[i][j]=sub(a[i][j],product_h(a[k][j],u[k][i]));
        }
    }
    V q=one;
    for(int i=0;i<5;i++){
        V diag=r[i];
        for(int j=i+1;j<5;j++){
            Z x=u[i][j];
            for(int k=i+1;k<j;k++)x=sub(x,times(inv[i][k],u[k][j]));
            inv[i][j]=x;  /* x is the negative inverse entry */
            diag+=norm(x)*r[j];
        }
        if(any(~((diag>splat(.99))&(diag<splat(102.)))))return 0;
        q*=one+s->eta[i]/diag;
    }
    return valid(q)&&keep(s,ix,6,1,q);
}
static inline int score6(Context *s,const int *ix,const Z *z){
    V one=splat(1.),v[5],h[5];
    for(int j=0;j<5;j++){v[j]=s->base[j];h[j]=splat(0.);}
    int p=0;
    for(int i=0;i<4;i++)for(int j=i+1;j<5;j++){
        V b=norm(z[p]);
        V e=s->scale[p++]*b;
        v[i]+=e; v[j]+=e;
        h[i]=peak(h[i],b); h[j]=peak(h[j],b);
    }
    V m=one,y=one;
    for(int j=0;j<5;j++){
        m*=one+s->signal[j]/v[j];
        y*=one+s->eta[j]*(one-splat((100./606.)*(100./606.))*h[j]);
    }
    if(!valid(m)||!valid(y)||!keep(s,ix,6,0,m))return 0;
    /* Regression on one column bounds the residual with four columns. */
    if(!any(y>=threshold(s,1)))return 1;
    s->counts[2]++;
    return score6_zf(s,ix,z);
}

static int walk4(Context *s,int d,int lo,int hi,const Flag *allow,const Z *waves){
    int ix[4],l=d*d;
    for(int i0=lo;i0<hi;i0+=1){
        ix[0]=i0; int y0=i0%d;
        int ymax0=y0;
        int p0=y0==0;
        Z sum0[3]; for(int a=0;a<3;a++)sum0[a]=waves[i0*3+a];
        for(int i1=i0+1;i1<l-2;i1+=1){
            if(!allow[i0*l+i1])continue;
            ix[1]=i1; int y1=i1%d;
            int ymax1=y1>ymax0?y1:ymax0;
            int p1=p0||y1==0;
            Z sum1[3]; for(int a=0;a<3;a++)sum1[a]=add(sum0[a],waves[i1*3+a]);
            for(int i2=i1+1;i2<l-1;i2+=1){
                if(!allow[i0*l+i2]||!allow[i1*l+i2])continue;
                ix[2]=i2; int y2=i2%d;
                int ymax2=y2>ymax1?y2:ymax1;
                int p2=p1||y2==0;
                Z sum2[3]; for(int a=0;a<3;a++)sum2[a]=add(sum1[a],waves[i2*3+a]);
                int stride=p2?1:d;
                int start=i2+1; if(stride!=1) start=(start+d-1)/d*d;
                for(int i3=start;i3<l-0;i3+=stride){
                    if(!allow[i0*l+i3]||!allow[i1*l+i3]||!allow[i2*l+i3])continue;
                    ix[3]=i3; int y3=i3%d;
                    int ymax3=y3>ymax2?y3:ymax2;
                    int lastrow=i3/d, limit=lastrow*d+ymax3, mult=1;
                    for(int a=0;a<2;a++){int z=ix[a]+ix[3-a]; if(z!=limit){mult=z<limit?2:0;break;}}
                    if(!mult)continue;
                    s->counts[0]+=mult*(d-lastrow)*(d-ymax3); s->counts[1]++;
                    Z sum3[3]; for(int a=0;a<3;a++)sum3[a]=add(sum2[a],waves[i3*3+a]);
                    if(!score4(s,ix,sum3))return 0;
                }
            }
        }
    }
    return 1;
}

static int walk6(Context *s,int d,int lo,int hi,const Flag *allow,const Z *waves){
    int ix[6],l=d*d;
    for(int i0=lo;i0<hi;i0+=1){
        ix[0]=i0; int y0=i0%d;
        int ymax0=y0;
        int p0=y0==0;
        Z *sum0=s->work+0; for(int a=0;a<10;a++)sum0[a]=waves[i0*10+a];
        for(int i1=i0+1;i1<l-4;i1+=1){
            if(!allow[i0*l+i1])continue;
            ix[1]=i1; int y1=i1%d;
            int ymax1=y1>ymax0?y1:ymax0;
            int p1=p0||y1==0;
            Z *sum1=s->work+10; for(int a=0;a<10;a++)sum1[a]=add(sum0[a],waves[i1*10+a]);
            for(int i2=i1+1;i2<l-3;i2+=1){
                if(!allow[i0*l+i2]||!allow[i1*l+i2])continue;
                ix[2]=i2; int y2=i2%d;
                int ymax2=y2>ymax1?y2:ymax1;
                int p2=p1||y2==0;
                Z *sum2=s->work+20; for(int a=0;a<10;a++)sum2[a]=add(sum1[a],waves[i2*10+a]);
                for(int i3=i2+1;i3<l-2;i3+=1){
                    if(!allow[i0*l+i3]||!allow[i1*l+i3]||!allow[i2*l+i3])continue;
                    ix[3]=i3; int y3=i3%d;
                    int ymax3=y3>ymax2?y3:ymax2;
                    int p3=p2||y3==0;
                    Z *sum3=s->work+30; for(int a=0;a<10;a++)sum3[a]=add(sum2[a],waves[i3*10+a]);
                    for(int i4=i3+1;i4<l-1;i4+=1){
                        if(!allow[i0*l+i4]||!allow[i1*l+i4]||!allow[i2*l+i4]||!allow[i3*l+i4])continue;
                        ix[4]=i4; int y4=i4%d;
                        int ymax4=y4>ymax3?y4:ymax3;
                        int p4=p3||y4==0;
                        Z *sum4=s->work+40; for(int a=0;a<10;a++)sum4[a]=add(sum3[a],waves[i4*10+a]);
                        int stride=p4?1:d;
                        int start=i4+1; if(stride!=1) start=(start+d-1)/d*d;
                        for(int i5=start;i5<l-0;i5+=stride){
                            if(!allow[i0*l+i5]||!allow[i1*l+i5]||!allow[i2*l+i5]||!allow[i3*l+i5]||!allow[i4*l+i5])continue;
                            ix[5]=i5; int y5=i5%d;
                            int ymax5=y5>ymax4?y5:ymax4;
                            int lastrow=i5/d, limit=lastrow*d+ymax5, mult=1;
                            for(int a=0;a<3;a++){int z=ix[a]+ix[5-a]; if(z!=limit){mult=z<limit?2:0;break;}}
                            if(!mult)continue;
                            s->counts[0]+=mult*(d-lastrow)*(d-ymax5); s->counts[1]++;
                            Z *sum5=s->work+50; for(int a=0;a<10;a++)sum5[a]=add(sum4[a],waves[i5*10+a]);
                            if(!score6(s,ix,sum5))return 0;
                        }
                    }
                }
            }
        }
    }
    return 1;
}


API int screen(int n,int d,int begin,int end,int capacity,
    const Flag *allow,const V *parameters,const Z *waves,
    double *best,int *used,double *scores,int *indices,Count *counts,Z *work){
    if(!((n==4&&d>=3&&d<=18)||(n==6&&d>=3&&d<=12)))return -1;
    if(begin<0||begin>=end||end>d||capacity<1||capacity>1000000)return -2;
    if(!allow||!parameters||!waves||!best||!used||!scores||!indices||!counts)return -3;
    if(!work||(((Count)parameters|(Count)waves|(Count)work)&31)!=0)return -4;
    for(int i=0;i<8;i++)if(used[i]!=0||best[i]!=0.)return -5;
    counts[0]=counts[1]=counts[2]=0;
    Context a={best,scores,used,indices,capacity,counts,parameters,parameters+5,parameters+10,parameters+15,work};
    return n==4?walk4(&a,d,begin,end,allow,waves):walk6(&a,d,begin,end,allow,waves);
}
