function est_coeffs = solution(x_dist_noisy, y_dist_noisy, coeff_N, GRID_ROWS, GRID_COLS, SPACING)

R = GRID_ROWS;
C = GRID_COLS;
s = SPACING;
N = coeff_N;

[u, v] = meshgrid(0:C-1, 0:R-1);
u = (u - (C-1)/2) * s;
v = (v - (R-1)/2) * s;

%Stack grid points column-wise: 2 x M
Plocal = [u(:)'; v(:)'];
M = size(Plocal, 2);

%Get the observed (distorted + noisy) points from input
Pobs = [x_dist_noisy(:)'; y_dist_noisy(:)'];

%Initialize all the distortion coefficients to zero
k = zeros(N,1);
%%
% *----Alternating Least Squares Iteration----* 

numIter = 100;
tol = 1e-10;
k_prev = k;

for iter = 1:numIter
    %First, pose
    if iter == 1
        r_est = sqrt(sum(Pobs.^2,1));
    else
        r_est = vecnorm(Pideal_est(), 2);
    end

    D_est = 1;
    for n = 1:N %D N degree Polynomial
        D_est = D_est + k(n) * r_est.^n;
    end 

    Phat = Pobs ./ D_est; %undistortion
    
    %Set up Ax=bvec
    A = zeros(2*M,4);
    bvec = zeros(2*M,1);

    for i = 1:M %fill in the Matrix A
        u = Plocal(1,i);
        v = Plocal(2,i);

        A(2*i-1,:) = [ u, -v, 1, 0 ];
        A(2*i  ,:) = [ v,  u, 0, 1 ];

        bvec(2*i-1) = Phat(1,i);
        bvec(2*i)   = Phat(2,i);
    end
    
    x = (A' * A) \ (A' * bvec); %solve the system
    
    %normalize the rotating terms
    a = x(1);
    b_rot = x(2);
    s = sqrt(a^2 + b_rot^2);
    a = a / s;
    b_rot = b_rot / s;

    %calculate R and t
    theta = atan2(b_rot, a);
    Rmat = [cos(theta) -sin(theta);
            sin(theta)  cos(theta)];
    t = x(3:4);

    %Estimate Distortion
    Pideal_est = Rmat * Plocal + t;
    r = sqrt(sum(Pideal_est.^2,1)); %calculate the radius

    %now set up the second system
    A = zeros(2*M,N); %Combined matrix to store all the smaller ones
    bvec = zeros(2*M,1);

    for i = 1:M
        xi = Pideal_est(1,i);
        yi = Pideal_est(2,i);

        for n = 1:N
            A(2*i-1,n) = xi * r(i)^n;
            A(2*i  ,n) = yi * r(i)^n;
        end

        bvec(2*i-1) = Pobs(1,i) - xi;
        bvec(2*i)   = Pobs(2,i) - yi;
    end

    k = inv((A'*A))*A'*bvec; %solve by using normal equation

    %check for convergence
    if norm(k - k_prev) < tol
        break;
    end
    k_prev = k;
end
%Finallyreturn estimated radial distortion coefficients
est_coeffs = k;
end