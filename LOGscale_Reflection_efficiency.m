clear all
%Model: a sphere of capsule implanted in a muscle phantom. 
% Radius of the capsule is a
%Depth of the implantation is b

%tissue dielectric properties
eps0=8.85e-12;
eps=eps0*53; %muscle permittivity
u=4*pi*1e-7;
seg=1.71;
f=2.4e9;  %f=2.4GHz
w=f*2*pi;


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

alpha=real(gama1);
beta=imag(gama1);

%model dimension
N=100;
max=50;
min=0.5;
eff_r_TM=zeros(5,N);
eff_r_TE=zeros(5,N);
d=min/kr:(max-min)/(N-1)/kr:max/kr;

for n=1:5
Z_te1=-1i*eta1*(SCsphbesh(n,k1*d)./dSCsphbesh(n,k1*d));
Z_te2=-1i*eta2*(SCsphbesh(n,k2*d)./dSCsphbesh(n,k2*d));
T_te=real(abs(2*Z_te2./(Z_te1+Z_te2)).^2./Z_te2)./real(1./Z_te1);
eff_r_TE(n,:)=abs(T_te);
end

for n=1:5
Z_tm1=1i*eta1*(dSCsphbesh(n,k1*d)./SCsphbesh(n,k1*d));
Z_tm2=1i*eta2*(dSCsphbesh(n,k2*d)./SCsphbesh(n,k2*d));
T_tm=real(abs(2*Z_tm2./(Z_tm1+Z_tm2)).^2./Z_tm2)./real(1./Z_tm1);

eff_r_TM(n,:)=abs(T_tm);
end

eff_r_TE=log10(eff_r_TE);
eff_r_TM=log10(eff_r_TM);

figure
% semilogy (d*kr,Z)
plot(d*kr,eff_r_TM)
legend('1','2','3','4','5')
xlabel('\betaphantom*d')
ylabel('Reflection efficiency of TM mode (dB)')

grid on

figure
% semilogy (d*kr,Z)
plot(d*kr,eff_r_TE)
legend('1','2','3','4','5')
xlabel('\betaphantom*d')
ylabel('Reflection efficiency of TE mode (dB)')

grid on

figure
plot(d*kr,eff_r_TM(1,:),d*kr,eff_r_TE(1,:),d*kr,eff_r_TM(5,:),d*kr,eff_r_TE(5,:))
legend('TM10','TE10','TM5X','TE5X')
xlabel('\betaphantom*d')
ylabel('Reflection efficiency (dB)')

grid on