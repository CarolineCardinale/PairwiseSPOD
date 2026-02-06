function [Q,tau,time]=makeTauVary(qActual,sMin,sMax,seed)
rng(seed)
nt=size(qActual,2);
l=floor(nt/sMin);
r1=floor(unifrnd(sMin,sMax+1,l,1));
tFull=zeros(l,2);
tFull(1,:)=[1 2];
for j=1:l
    tFull(j+1,:)=tFull(j,:)+r1(j);
    if tFull(j+1,2)>nt
        break
    end
end
Ns=j;
tau=r1(1:Ns-1);
tSecs=tFull(1:Ns,:);
time=reshape(tSecs',1,[]);
Q=qActual(:,time);
end
