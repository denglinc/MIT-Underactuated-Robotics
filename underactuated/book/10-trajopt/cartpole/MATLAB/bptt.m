% =========================================================================
% This trajectory optimization method using back propagation through time 
% to calculate the gradients and gradient descent to optimize the
% trajectory
% =========================================================================
function utape = bptt(utape0,x,DYNAMICS,GRADIENTS,param)
    utape = gradient_descent(utape0,x,DYNAMICS,GRADIENTS,param);
end


% =========================================================================
% This function implements gradient descent optimization
% =========================================================================
function utape = gradient_descent(utape0,x,DYNAMICS,GRADIENTS,param)

x0 = x; % initial state position
eta = param.eta; % gradient descent optimization gain

[J_old, dJdalpha_old] = bptt_gradients(utape0, x0, DYNAMICS, GRADIENTS, param);
utape_old = utape0;

for k = 1:param.iter
    % Propose candidate step from last accepted control tape
    utape_try = utape_old - eta * dJdalpha_old';
    [J_try, dJdalpha_try] = bptt_gradients(utape_try, x0, DYNAMICS, GRADIENTS, param);

    if J_try < J_old
        utape_old = utape_try;
        J_old = J_try;
        dJdalpha_old = dJdalpha_try;
        eta = 1.1 * eta;
    else
        eta = 0.5 * eta;
    end
end

utape = utape_old;

end

% =========================================================================
% This function uses backprop to compute the gradients
% alpha reperesents the parameters for the open-loop policy. In this case
% alpha represents a control input at each discrete time-step
% =========================================================================

function [J,dJdalpha] = bptt_gradients(alpha,x0,DYNAMICS,GRADIENTS,param)

dt=param.dt; % discrete time interval
xd=param.xd; % final goal state

% construct time vector
ti=0;
N=length(alpha);
T=ti:dt:(N-1)*dt;
tf=T(N);
utape=alpha;

x=x0;
xtape = zeros(length(x0), N);
for k=1:N
    % roll out the dynamics
    xtape(:,k) = x;  % store current state
    xdot = DYNAMICS(T(k), x, utape(k), param); 
    x = x + xdot*dt; % euler integrate
end


% plot first state against second state
figure(24)
plot(xtape(1,:),xtape(2,:),xd(1),xd(2),'o',x0(1),x0(2),'*'); 
xlabel('x-coordinate (m)');
ylabel('z-coordinate (m)');
title ('Real-time Planning');
axis([param.xL param.xU param.yL param.yU]);drawnow;

% compute the gradients of the cost function using backpropagation 
dJdalpha = compute_gradients(xtape,utape,N,param,GRADIENTS);

% compute the cost
J=cost(xtape,utape,param) + finalCost(xtape(:,N),param);

end

% =========================================================
% This function returns the gradients by
% integrating the adjoint equations
% =========================================================
function dJdalpha = compute_gradients(x,u,N,param,GRADIENTS)

dt=param.dt;
Q=param.Q .* dt;
R=param.R .* dt;
Qend=param.Qend;
xd=param.xd;

nX = size(x, 1);
I = eye(nX);

% Terminal cost J_f = (x_N - xd)' * Qend * (x_N - xd), running cost sums k = 1..N-1,
% so dJ/du_N = 0 and terminal adjoint is lambda_N = dJ_f / dx_N
lambda = 2 * Qend * (x(:,N) - xd);
dJdalpha = zeros(N, 1);

for n=N-1:-1:1 % integrate discrete adjoint equations backwards in time
    [dfdx,dfdu] = GRADIENTS(0,x(:,n),u(:,n),param);
    dgdx = 2 * Q * x(:,n);
    dgdu = 2 * R * u(:,n);

    % dJ/du_n = dg_n/du_n + (df_n/du_n * dt)' * lambda_n
    dJdalpha(n) = dgdu + (dfdu * dt)' * lambda;

    % lambda_{n-1} = dg_n/dx_n + (I + df_n/dx_n * dt)' * lambda_n
    lambda = dgdx + (I + dfdx * dt)' * lambda;
end

end

% =============================================================
% This function defines the instantaneous cost (i.e. g(x,u))
% =============================================================
function J = cost(X,u,param)

R=param.R;
Q=param.Q;
dt=param.dt;

%%implement the discrete time running cost
J = 0;
for k = 1:size(X, 2)-1
    J = J + (X(:,k)' * Q * X(:,k) +  u(k) * R * u(k)) * dt;
end
end

% =============================================================
% Implements a final cost
% =============================================================
function Jf = finalCost(X,param)

xd=param.xd;
Qend=param.Qend;

%5implement the final cost
Jf = (X - xd)' * Qend * (X - xd);
end
