clear all
%Model: a sphere of capsule implanted in a muscle phantom. 
% Radius of the capsule is a
%Depth of the implantation is b

%tissue dielectric properties
eps0=8.85e-12;
eps=eps0*52.8; %muscle permittivity
u=4*pi*1e-7;
seg=0.78;
f=403.5e6;  %f=2.4GHz
w=f*2*pi;



%constitutive parameters
y1=1i*w*eps+seg;
z1=1i*w*u;
y2=1i*w*eps0;
z2=1i*w*u;

eta1=sqrt(z1/y1);
eta2=sqrt(z2/y2);

gama1=sqrt(y1*z1);
gama2=sqrt(y2*z2);

k1=sqrt(-y1*z1);
k2=sqrt(-y2*z2);

kr=real(k1);
ki=-imag(k1);

%model dimension
a= 1e-3;
n=1;
d=90e-3;


    
    %er
    Z_te1=-1i*eta1*(SCsphbesh(n,k1*d)./dSCsphbesh(n,k1*d));
    Z_te2=-1i*eta2*(SCsphbesh(n,k2*d)./dSCsphbesh(n,k2*d));
    er_te=real(abs(2*Z_te2./(Z_te1+Z_te2)).^2./Z_te2)./real(1./Z_te1);

    Z_tm1=1i*eta1*(dSCsphbesh(n,k1*d)./SCsphbesh(n,k1*d));
    Z_tm2=1i*eta2*(dSCsphbesh(n,k2*d)./SCsphbesh(n,k2*d));
    er_tm=real(abs(2*Z_tm2./(Z_tm1+Z_tm2)).^2./Z_tm2)./real(1./Z_tm1);

    %en
    eff_TE=real(1i*((eta1)^-1).*(dSCsphbesh(n,k1.*d)).*conj(SCsphbesh(n,k1.*d)))./real(1i*((eta1)^-1).*(SCsphbesh(n-1,k1.*a)-n./(k1.*a).*SCsphbesh(n,k1.*a)).*conj(SCsphbesh(n,k1.*a)));
    eff_TM=real(1i*eta1.*(dSCsphbesh(n,k1.*d)).*conj(SCsphbesh(n,k1.*d)))./real(1i*eta1.*(SCsphbesh(n-1,k1.*a)-n./(k1.*a).*SCsphbesh(n,k1.*a)).*conj(SCsphbesh(n,k1.*a)));

    Gain_TE=(2*n+1)/2.*eff_TE.*er_te;
    Gain_TM=(2*n+1)/2.*eff_TM.*er_tm;
    dbgain_TE=10*log10(Gain_TE);
    dbgain_TM=10*log10(Gain_TM);
    %ep
  eff_pro=exp(2*ki*(a-d));

    Gain_max=Gain_TM+Gain_TE;
    dbgain_max=10*log10(Gain_max);
    ratio=sqrt(Gain_TE/Gain_TM);

    tao=0.4;
    Gain_arb=4*pi*(tao*sqrt(eff_TE.*er_te)+sqrt(eff_TM.*er_tm))^2/(8*pi/3*(tao^2+1));

    test_te=eff_TE/eff_pro;
    test_tm=eff_TM/eff_pro;

    test_te_db = 10*log10(test_te);
    test_tm_db = 10*log10(test_tm);

