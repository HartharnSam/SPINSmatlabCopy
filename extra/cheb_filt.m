function F_filt = cheb_filt(f, params)
%FUNCTION_NAME - Runs lowpass filter for function, f, on chebyshev grid
%Optional file header info (to give more details about the function than in the H1 line)
%
% Inputs:
%    input1 - Description
%    input2 - Description
%
% Outputs:
%    output1 - Description
%
% Other m-files required: none
% Subfunctions: none
% MAT-files required: none
%
% See also:
% Author: Sam Hartharn-Evans, Marek Stastna
% Department of Geography and Environmental Sciences, Northumbria University
% email address: sam.hartharn-evans@northumbria.ac.uk
% GitHub: https://github.com/HartharnSam
% 29-Jul-2026; Last revision: 29-Jul-2026
% MATLAB Version: 26.1.0.3312084 (R2026a) Update 4
%
%%% CODE %%%

% physical parameters and grid
N = params.Nz-1;
Ne=2*N;
[~,xc]=cheb(N);
L = params.Lz;

x=0.5*(xc+1)*L;

F_filt = f.*NaN;

for jj = 1:params.Nx

    fint=f(2:(N))';
    fext=[f(jj, :)';flipud(fint)];
    fextf=fft(fext);

    % create the wave numbers if you want filters that are functions of k
    dk=2*pi/L;
    ksvec=zeros(size(x));
    ksvec(1)=0; ksvec(Ne/2+1)=0;
    for ii=2:(Ne/2)
        ksvec(ii)=ii-1;
        ksvec(Ne/2+ii)=-Ne/2 + ii -1;
    end
    k = ksvec*dk; k2 = k.*k;
    % other filters
    %low pass
    mycutoffi = 50;
    myfilt = zeros(size(k));
    myfilt(1) = 1;
    myfilt(2:mycutoffi+1) = 1;
    myfilt(Ne-mycutoffi+1:Ne) = 1;
    %filter
    fefilt = real(ifft(fextf.*myfilt));
    fe = fefilt(1:N+1);

    F_filt(jj, :) = fe';
end