%%
clear all; close all; clc;
addpath("src/")
%%
full_data=load("GL_example/GL_Q_white_30000_2.mat") %this is time resolved uniformly sample data
dt=1/full_data.fs % time step within snapshot pairs 
% replicate pairwise data from time resolved data
tau_min=10; % min snapshots between pairs
tau_max=30; % max snapshots between pairs
seed=2026;
[Q,tau,time]=makeTauVary(full_data.qActual,tau_min,tau_max,seed); % helper function for emulating pairwise data


% to run pairwise spod
X=Q(:,1:2:end-1); % first snapshot of each pair 
Y=Q(:,2:2:end); % second snapshot of each pair
t_x=time(1:2:end-1); % time first snapshot of each pair is taken / dt
tau=tau; % vector, tau(i) is number of snapshots between i and i+1 pair ie t_x(i+1)=t_x(i)+tau(i)



NP=200; % use 200 pairs to estimate each missing snapshot
Nr=40; % truncation of number of modes in SVD for DMD reconstruction


[QA,QB,tQr,weightA]=Assemble_fbProp_MOS(X,Y,NP,Nr,t_x,false);
QR=weightA.*QA+(1-weightA).*QB;


%%
nfft=240;
pOvl=0.75;
opts.nEig=5;
Nspod=size(tQr,2)
window1=nfft;

%% m(1) is actual
[L,P,f,Lc] = spod(full_data.qActual(:,tQr(1:Nspod)).',window1,[],floor(nfft*pOvl),dt,opts); % compute actual SPOD using only the estimated snapshot range
m(1).f=fftshift(f);
m(1).L=fftshift(L,1);
m(1).P=fftshift(P,1);
m(1).dispname="Actual"

%% m(2) is Q_r
[L,P,f,Lc] = spod(QR(:,1:Nspod).',window1,[],floor(nfft*pOvl),dt,opts);
m(2).f=fftshift(f);
m(2).L=fftshift(L,1);
m(2).P=fftshift(P,1);
m(2).dispname="Pairwise - Combined"
%% m(3) is Q_A
[L,P,f,Lc] = spod(QA(:,1:Nspod).',window1,[],floor(nfft*pOvl),dt,opts);
m(3).f=fftshift(f);
m(3).L=fftshift(L,1);
m(3).P=fftshift(P,1);
m(3).dispname="Pairwise - Forward"
% 
%% m(4) is Q_B
[L,P,f,Lc] = spod(QB(:,1:Nspod).',window1,[],floor(nfft*pOvl),dt,opts);
m(4).f=fftshift(f);
m(4).L=fftshift(L,1);
m(4).P=fftshift(P,1);
m(4).dispname="Pairwise - Backward"

%% plotting
mode_plot=[1,3]

for ii=mode_plot
    figure
    for jj=1:3
        plot(m(jj).f.*2*pi, abs(m(jj).L(:,ii)), 'DisplayName', m(jj).dispname);
        hold on;
    end
    set(gca,'YScale','log')
    xlim([-2.5,2.5])
    xlabel('\omega');
    ylabel('\lambda');
    title(sprintf('Mode %d', ii));
    legend show;
end