function [QA,QB,tQr,weightA]=Assemble_fbProp_MOS(X,Y,NP,nModes,tX,subtract_mean)
% [QA, QB, tQr, weightA] = Assemble_fbProp_MOS(X, Y, NP, nModes, tX)
%
% INPUTS:
%   X        - first snapshot of each pair (nx,nt)
%   Y        - first snapshot of each pair (nx,nt)
%   NP       - number of pairs used to assemble each DMD matrix
%   nModes   - number of POD modes to project onto and propogate in time.
%   tX       - (nt) tX(i)*dt is the time X(:,i) was taken, tau(i)=tX(i+1)-tx(i)
%   subtract_mean - whether to subtract block mean before DMD
%
% OUTPUTS:
%   QA       - Estimated sequential time series from forward propogation 
%   QB       - Estimated sequential time series from backward propogation 
%   tQr      - tQr(i)*dt is the time that Q*(i) is estimating. 
%   weightA  - Weighting matrix to combine QA and QB later
NT=size(X,2);
NX=size(X,1);
Ns=NT-NP+1;
idxSec=NP/2:NT-NP/2-1; 
Nr=tX(idxSec(end))-tX(idxSec(1))+2;
tQr=(0:Nr-1)+tX(idxSec(1));
QA=zeros(NX,Nr,'single');
QB=zeros(NX,Nr,'single');
Ngaps=Ns-1;
k=0;
weightA=zeros(1,Nr);

for jj=1:Ngaps-1 
    % Data windows
    X_A_raw = X(:,idxSec(jj)+(-(NP/2-1):NP/2));
    Y_A     = Y(:,idxSec(jj)+(-(NP/2-1):NP/2));
    X_B_raw = Y(:,idxSec(jj+1)+(-(NP/2-1):NP/2));
    Y_B     = X(:,idxSec(jj+1)+(-(NP/2-1):NP/2));

    % Centering
    meanA = mean([X_A_raw,Y_A], 2);
    meanB = mean([X_B_raw, Y_B], 2);
    if ~subtract_mean
        meanA=meanA.*0;
        meanB=meanB.*0;
    end
    X_A_c = X_A_raw - meanA;
    X_B_c = X_B_raw - meanB;

    % --- EIGS vs SVD Logic ---
    if NX < size(X_A_c, 2)
        % Direct SVD for "Wide" matrices (NX < NT)
        [U_A, S_A, V_A] = svds(X_A_c, nModes);
        [U_B, S_B, V_B] = svds(X_B_c, nModes);
    else
        % Method of Snapshots for "Tall" matrices (NX > NT)
        [V, D] = eigs(X_A_c' * X_A_c, nModes);
        [D, idx] = sort(diag(D), 'descend');
        V_A = V(:, idx);
        S_A = diag(sqrt(D));
        U_A = X_A_c * V_A / S_A; % Economy reconstruction

        [V, D] = eigs(X_B_c' * X_B_c, nModes);
        [D, idx] = sort(diag(D), 'descend');
        V_B = V(:, idx);
        S_B = diag(sqrt(D));
        U_B = X_B_c * V_B / S_B;
    end

    % Reduced operators
    Atilde = U_A' * (Y_A-meanA) * V_A / S_A;
    Btilde = U_B' * (Y_B-meanB) * V_B / S_B;
    
    A = @(v) (U_A * (Atilde * (U_A' * v)));
    B = @(v) (U_B * (Btilde * (U_B' * v)));

    lGap = tX(idxSec(jj+1)) - tX(idxSec(jj)) + 2;
    QgapA = zeros(NX, lGap);
    QgapB = zeros(NX, lGap);
    
    % Initial conditions for gap
    QgapA(:,1:2) = [X(:,idxSec(jj)) Y(:,idxSec(jj))];
    QgapB(:,lGap-1:lGap) = [X(:,idxSec(jj+1)) Y(:,idxSec(jj+1))];
    
    for ii=1:lGap-4
        QgapA(:,2+ii) = A(QgapA(:,2+ii-1) - meanA) + meanA;
        QgapB(:,lGap-1-ii) = B(QgapB(:,lGap-ii) - meanB) + meanB;
    end
    
    weightA(:,k+(1:lGap-1)) = [0 linspace(1,0,lGap-2)];
    QA(:,k+(1:lGap-2)) = QgapA(:,1:end-2);
    QB(:,k+(1:lGap-2)) = QgapB(:,1:end-2);
    k = k + lGap - 2;
end

% Finalizing last points
QA(:,k+1:k+2) = [X(:,idxSec(end)) Y(:,idxSec(end))];
QB(:,k+1:k+2) = [X(:,idxSec(end)) Y(:,idxSec(end))];
weightA(:,k+1:k+2) = [0 1];

QA = single(QA);
QB = single(QB);
end