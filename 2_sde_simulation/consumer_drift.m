function dX = consumer_drift(~, X, n_sp, e1, e2, mu, R_0, d, a, A, mI1, mE1, mI2, mE2, n)
% Drift for the resource competition SDE (Appendix S1, Sections S1-S2).
% d is shared consumer mortality, and R_0 is the half-saturation constant.
% For dispersal (main text Eq. 3), mIk = mEk = m_k.

if n_sp==1

    % ensure column
    X = X(:);
    N = X(1:n);    % N_i
    R = X(n+1:2*n);% R_i

    % drift for N (vector n x 1)
    % The manuscript uses a shared scalar R_0; the code also accepts a vector.
    if isscalar(R_0)
        R_0_vec = R_0 * ones(n,1);
    else
        R_0_vec = R_0(:);
    end

    % Monod uptake converted to consumer growth (Eq. S1.1).
    uptake = e1 * mu .* R ./ (R_0_vec + R);
    dNdt = N .* (uptake - d) + mI1 * (sum(N) - N) ./ (n-1) - mE1 * N;

    % drift for R
    dRdt = a * (A(:) - R) - mu * ( N .* R ./ (R_0_vec + R) );

    dX = [dNdt; dRdt];   % 10 x 1 column

end

if n_sp==2

    % ensure column
    X = X(:);
    N1 = X(1:n);
    N2 = X(n+1:2*n);
    R = X(2*n+1:3*n);

    % deterministic drift for N (vector n x 1)
    % The manuscript uses a shared scalar R_0; the code also accepts a vector.
    if isscalar(R_0)
        R_0_vec = R_0 * ones(n,1);
    else
        R_0_vec = R_0(:);
    end

    % Monod uptake converted to consumer growth (Eq. S1.1).
    uptake1 = e1 * mu .* R ./ (R_0_vec + R);
    uptake2 = e2 * mu .* R ./ (R_0_vec + R);
    dN1dt = N1 .* (uptake1 - d) + mI1 * (sum(N1) - N1) ./ (n-1) - mE1 * N1;
    dN2dt = N2 .* (uptake2 - d) + mI2 * (sum(N2) - N2) ./ (n-1) - mE2 * N2;

    % drift for R
    dRdt = a * (A(:) - R) - mu * ( (N1+N2) .* R ./ (R_0_vec + R) );

    dX = [dN1dt; dN2dt; dRdt];   % 15 x 1 column


end

end
