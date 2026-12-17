// Finite algebra cross-checks of Section 9.4.
// Compile as C++17. The toy test deliberately uses arrays for its reference.
// It checks lifted power series and node functionals, without a search or a log.
#include <array>
#include <cassert>
#include <iostream>
#include <cstdint>
#include <utility>
#include <vector>
using namespace std;

constexpr int K=4, N=K+2, H=(N+1)/2, R0=N+3, MU=N+H, MT=1800;

template<class T> T power(T x, int64_t n) {
    assert(n>=0);
    T a(1);
    while(n) {
        if(n&1) a=a*x;
        n>>=1;
        if(n) x=x*x;
    }
    return a;
}

template<int p> struct Ring {
    constexpr static int prime=p,m=p==2?12:8,q=p==2?4096:6561,mod=p*p;
    int a[m]{};
    Ring()=default;
    Ring(int x) {a[0]=(x%mod+mod)%mod;}
    static Ring gen() { Ring x; x.a[1]=1; return x; }
    bool operator==(Ring b) const { for(int i=0;i<m;++i) if(a[i]!=b.a[i]) return false; return true; }
    Ring red() const { Ring r; for(int i=0;i<m;++i) r.a[i]=a[i]%p; return r; }
    Ring operator+(const Ring& b) const {Ring r; for(int i=0;i<m;++i) r.a[i]=(a[i]+b.a[i])%mod; return r;}
    Ring operator-(const Ring& b) const {Ring r; for(int i=0;i<m;++i) r.a[i]=(a[i]+mod-b.a[i])%mod; return r;}
    Ring operator*(const Ring& b) const {
        int x[2*m-1]{};
        for(int i=0;i<m;++i) for(int j=0;j<m;++j) x[i+j]+=a[i]*b.a[j];
        for(int i=2*m-2;i>=m;--i) {
            // Monic lifts of the two small Conway polynomials.
            int z=(x[i]%mod+mod)%mod;
            if constexpr(p==2) {
                for(int j:{0,1,3,5,6,7}) x[i-m+j]-=z;
            } else {
                for(int j:{0,1,2,5}) x[i-m+j]-=2*z;
                x[i-m+4]-=z;
            }
        }
        Ring r;
        for(int i=0;i<m;++i) r.a[i]=(x[i]%mod+mod)%mod;
        return r;
    }
    Ring inv() const {
        Ring r=power(*this,p*(q-1)-1);
        assert(r*(*this)==Ring(1));
        return r;
    }
    Ring spow(int n) const { return n<0?power(inv(),-n):power(*this,n); }
};

template<class R> struct Ser {
    R a[N]{};
    Ser()=default;
    Ser(int n) {a[0]=R(n);}
    Ser(R r) {a[0]=r;}
    Ser operator+(const Ser& b) const {Ser r; for(int i=0;i<N;++i) r.a[i]=a[i]+b.a[i]; return r;}
    Ser operator-(const Ser& b) const {Ser r; for(int i=0;i<N;++i) r.a[i]=a[i]-b.a[i]; return r;}
    Ser operator*(const Ser& b) const {
        Ser r;
        for(int i=0;i<N;++i) for(int j=0;j+i<N;++j) r.a[i+j]=r.a[i+j]+a[i]*b.a[j];
        return r;
    }
    Ser inv() const {
        Ser r;
        r.a[0]=a[0].inv();
        for(int i=1;i<N;++i) {
            R x;
            for(int j=1;j<=i;++j) x=x+a[j]*r.a[i-j];
            r.a[i]=(R(0)-x)*r.a[0];
        }
        return r;
    }
    Ser spow(int n) const {return n<0?power(inv(),-n):power(*this,n);}
    R eval(R t, int lim=K+1) const {
        R x;
        for(int i=lim-1;i>=0;--i) x=x*t+a[i];
        return x;
    }
};

template<class T> struct Jet {
    T x{},s{},u{};
    Jet()=default;
    Jet(int a) : x(a) {}
    Jet(T v, T b=T(0), T c=T(0)) : x(v),s(b),u(c) {}
    Jet operator+(const Jet& b)const{return Jet(x+b.x,s+b.s,u+b.u);}
    Jet operator-(const Jet& b)const{return Jet(x-b.x,s-b.s,u-b.u);}
    Jet operator*(const Jet& b)const{return Jet(x*b.x,s*b.x+x*b.s,u*b.x+x*b.u);}
};

template<class T> pair<T,T> invariants(T a1,T a2,T a3,T a4,T a6) {
    T b2=a1*a1+T(4)*a2,b4=T(2)*a4+a1*a3,b6=a3*a3+T(4)*a6;
    T b8=b2*a6-a1*a3*a4+a2*a3*a3-a4*a4;
    T c4=b2*b2-T(24)*b4;
    T delta=T(9)*b2*b4*b6-b2*b2*b8-T(8)*b4*b4*b4-T(27)*b6*b6;
    return {c4,delta};
}

template<class T> T shifted_theta(T t,T U) {
    T f;
    for(int l=-R0;l<=R0;++l) {
        int e=l*(l-1)/2;
        if(e<R0) f=f+T(l%2?-1:1)*power(t,e)*power(U,R0+l);
    }
    return f;
}

template<int p, class T> pair<Jet<T>,Jet<T>> equations(T t0,T S0,T U0,T xi,T xj,T ai,T aj,int which=2) {
    using J=Jet<T>;
    J t(t0), S(S0,T(1),T(0)), U(U0,T(0),T(1));
    J A4,A6,CU=power(U,R0+1), v=power(J(1)-U,2),DU=power(U,R0)*v;
    for(int a=1;a<R0;++a) for(int k=1;a*k<R0;++k) {
        J tt=power(t,a*k);
        A4=A4-J(5*a*a*a)*tt;
        A6=A6-J((5*a*a*a+7*a*a*a*a*a)/12)*tt;
        CU=CU+J(k)*tt*v*(power(U,R0+k)+power(U,R0-k)-J(2)*power(U,R0));
    }
    auto [cT,dT]=invariants(J(1),J(0),J(0),A4,A6);
    J a1=J(1)+S,a2=S,a3=S,a4=S,a6=S;
    auto [cE,dE]=invariants(a1,a2,a3,a4,a6);
    J F0=dE*power(cT,3)-dT*power(cE,3);
    J G,rn,rd;
    if constexpr(p==2) {G=a1*a1; rn=J(0)-a3; rd=a1;}
    else { G=a1*a1+J(4)*a2; rd=G; rn=J(2)*G*G*A4-J(2)*a4-a1*a3; }
    J Xn=G*rd*CU+rn*DU,Xd=rd*DU;
    J x=J(xi)+(J(ai)-J(xi))*S, y=J(xj)+(J(aj)-J(xj))*S;
    if(which==0) return {F0,Xn-Xd*x};
    if(which==1) return {F0,Xn-Xd*y};
    J Li=a1*x+a3,Lj=a1*y+a3;
    J Ni=power(x,3)+a2*x*x+a4*x+a6,Nj=power(y,3)+a2*y*y+a4*y+a6;
    J d2=(x-y)*(x-y), C=Ni+Nj-(a2+x+y)*d2, w=d2*Xn-C*Xd;
    J F1=w*w-Li*Lj*w*Xd-(Li*Li*Nj+Lj*Lj*Ni+J(4)*Ni*Nj)*Xd*Xd;
    return {F0,F1};
}

template<class R> vector<vector<R>> grid(R c,int M,int upto) {
    auto cp=[&](int64_t e){return power(c,e);};
    R last=cp(M-1), y=cp(M), one(1);
    vector<R> ph(upto+1);
    ph[0]=R(M%2?-1:1)*cp((int64_t)M*(M-1)/2);
    for(int i=1;i<=upto;++i) ph[i]=ph[i-1]*(y-cp(i-1))*(last*(one-cp(i))).inv();
    R dp(1);
    for(int i=1;i<M;++i) dp=dp*(one-cp(i));
    vector<vector<R>> out;
    R nextq;
    for(int j=0;j<M;++j) {
        R z=cp(j),zi=z.inv(),dpi=dp.inv(),q;
        vector<R> row{z};
        for(int h=0;h<=upto;++h) {
            q=(q-ph[h])*zi;
            row.push_back(q*dpi);
        }
        if(j>0) assert(nextq==q);
        out.push_back(row);
        if(j+1<M) {
            nextq=((last-cp(upto-1))*ph[upto]+last*(z-c.inv())*q)*(cp(upto)*(z-last)).inv();
            dp=R(-1)*dp*cp(M-2-j)*(one-cp(j+1))*(one-cp(M-1-j)).inv();
        }
    }
    return out;
}

template<class R> R binom_power(R V,R c,int a) {
    R out, q(1), cp=c.spow(a), ci=c.inv();
    int bc=1;
    for(int j=0;j<N;++j) {
        if(j) bc=bc*(a-j+1)/j;
        out=out+R(bc)*cp*q;
        cp=cp*ci;
        q=q*(V-c);
    }
    return out;
}

template<int p> void run() {
    using R=Ring<p>;
    using T=Ser<R>;
    R z=R::gen(),ui=z,uj=z*z,beta=ui*uj,one(1);
    R xi=ui*power((one-ui).inv(),2),xj=uj*power((one-uj).inv(),2);
    R ai=power(z,7),aj=power(z,12);
    T t; t.a[1]=one;
    auto solve=[&](int which) {
        T S,U;
        U.a[0]=which==0?ui:(which==1?uj:beta);
        for(int j=0;j<N;++j) {
            auto [f,h]=equations<p>(t,S,U,T(xi),T(xj),T(ai),T(aj),which);
            if(j==0) assert(f.x.a[0]==R() && h.x.a[0]==R());
            else {
                S.a[j]=(R()-f.x.a[j])*f.s.a[0].inv();
                U.a[j]=(R()-h.x.a[j]-h.s.a[0]*S.a[j])*h.u.a[0].inv();
            }
        }
        auto [f,h]=equations<p>(t,S,U,T(xi),T(xj),T(ai),T(aj),which);
        for(int i=0;i<N;++i) assert(f.x.a[i]==R() && h.x.a[i]==R());
        return pair<T,T>{S,U};
    };
    auto [S,U]=solve(2);
    auto V=solve(0).second*solve(1).second;
    for(int j=0;j<N;++j) assert(U.a[j].red()==V.a[j].red());
    auto [f,h]=equations<p>(t,S,U,T(xi),T(xj),T(ai),T(aj));
    T p00=f.s.inv(),p11=h.u.inv(),p10=T(0)-p00*p11*h.s;
    T th;
    for(int l=-R0;l<=R0;++l) {
        int e=l*(l-1)/2;
        if(e<N) th=th+T(l%2?-1:1)*power(t,e)*U.spow(l);
    }
    T target=th.spow(-3), dt,divs;
    for(int i=1;i<N;++i) {
        dt.a[i-1]=R(i)*S.a[i];
        divs.a[i-1]=S.a[i];
    }
    auto ratio=divs.spow(-K-1);
    auto ug=grid(z,MU,H-1),tg=grid(z,MT,K+1);
    R lam=power(z,13),rval,rdt,rratio;
    const R vt0=shifted_theta(R(0),beta);
    int zeroU=0;
    for(const auto &tr:tg) {
        R x=tr[0],x2=x*x,vw,dw;
        for(int j=0;j<=K;++j) vw=vw+tr[1+j]*power(lam,j);
        for(int j=1;j<=K+1;++j) dw=dw+tr[1+j]*R(j)*power(lam,j-1);
        R b00=p00.eval(x,2),b10=p10.eval(x,2),b11=p11.eval(x,2),ix2=x2.inv(),ix=x.inv();
        R acc,acdt,acratio;
        for(const auto &wu:ug) {
            R uu=wu[0],u=U.eval(x,4)+x2*uu;
            if(u.red()==R()) ++zeroU;
            R jtheta=binom_power(shifted_theta(x,u),vt0,-3)*binom_power(u,beta,3*R0);
            for(const auto &ws:ug) {
                R us=ws[0],s=S.eval(x,4)+x2*us;
                auto [F,G]=equations<p>(x,s,u,xi,xj,ai,aj);
                R phiS=us-ix2*b00*F.x;
                R phiU=uu-ix2*(b10*F.x+b11*G.x);
                R det=b00*b11*F.s*G.u;
                auto geom=[](R z){R a(1);for(int i=1;i<H;++i) a=a*z+R(1);return a;};
                R w=wu[H]*ws[H]*det*geom(phiS*us.inv())*geom(phiU*uu.inv())
                    *power(us*uu,H-1);
                acc=acc+w*jtheta;
                acdt=acdt+w*s;
                acratio=acratio+w*binom_power(s*ix,S.a[1],-K-1);
            }
        }
        rval=rval+vw*acc;
        rdt=rdt+dw*acdt;
        rratio=rratio+vw*acratio;
    }
    assert(rval==target.eval(lam));
    assert(rdt==dt.eval(lam));
    assert(rratio==ratio.eval(lam));
    cout<<"p="<<p<<", precision="<<p*p<<", q="<<R::q<<", checks=3, nodes="<<tg.size()*ug.size()*ug.size()
        <<", nonunit U pairs="<<zeroU<<endl;
}
int main() {run<2>();run<3>();}
