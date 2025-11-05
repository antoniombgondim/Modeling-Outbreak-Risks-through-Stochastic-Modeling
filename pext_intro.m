%% Section 1
city = ["Miami"];
i=1;
mu=1/7;
t0 = 0;
tf = 365*7;
b_mult = [1];%linspace(0,1/.8,12);
alphas=[1];
% Define parameters (example values, adjust as needed)
numCols = length(city);  % Number of cities
numRows = length(b_mult);  % Number of b_mult values
  % Example city array
array = cell(numCols, numRows);
% Create a single figure for all 4 plots
figure('Name', sprintf('Plots for %s', char(city(1))), 'NumberTitle', 'off', 'Position', [0, 0, 1400, 800]);

% Set up tiled layout with 2 rows and 2 columns
%tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

amps=ones(1,7*2);
%times=[0,70, 120,154, 187,210, 240,270];
%times = 1:8;
times=[1 51 101 151 201 251 300 350 400 450 4500 550 600 650] ;



% Loop through the 4 values of K (alphas)
for k = 1:length(alphas)
    alpha = alphas(k); % Get the current K value

    % Create a subplot for each K value
    nexttile; hold on;

% pre‐filter the event times
    nz     = amps ~= 0;
    t0s    = times(nz);
    t365s  = t0s + 365;

    for j = 1:numRows
        solver = sol(t0, tf, b_mult(j), alpha, city(i), times, amps);
        time   = tf - solver(:,1);
        idx    = time <= 365*7;
        time   = time(idx);
        cases  = min(1,round(solver(idx,2),4));
    
        % main curve
        plot(time, cases, 'DisplayName', sprintf('$b_{mult}=%.2f$', b_mult(j)));
    
        % intro at t where amp>0
        in1 = t0s  >= min(time) & t0s  <= max(time);
        t1  = t0s(in1);
        p1  = interp1(time, cases, t1);
        scatter(t1, p1, 60, 'ro', 'filled', 'DisplayName','Intro at t');
    
        % intro at t+365 where amp>0
        %in2 = t365s >= min(time) & t365s <= max(time);
        %t2  = t365s(in2);
        %p2  = interp1(time, cases, t2);
        %scatter(t2, p2, 80, 'bs', 'LineWidth',1.5, 'DisplayName','Intro at t+365');
    end

hold off;
xlabel('$\tau$', 'Interpreter','latex');
ylabel('$P_{extinction}(\tau)$', 'Interpreter','latex');
legend('Interpreter','latex','Location','northeastoutside','FontSize',6);
xlim([t0, t0+365*2]);
end



% Function Definitions
function solver = sol(t0, tf, b_mult,alpha,city, times, amps)
    yeah = @(s, q) model(s,q,b_mult,alpha,city,tf, times, amps);
   % options = odeset('RelTol',1e-4,'AbsTol',1e-6);
    [s, q] = ode23s(yeah, linspace(t0,tf,tf-t0+1), [0; 0; 0; 0; 0; 0]);
    solver = [s, q];
end

function dqdt = model(s,q,b_mult,alpha,city,t, times, amps)
    % Reuse the parameters from the main section, or pass them as inputs if needed
    if city=="Miami Beach"
        Sh0 = 8e+4;
        P7 = @(t) 0;
        k_ratio = 1;
        k = k_ratio*Sh0;
       
        
%%%%%%%%%%%%%%%%% Initial Conditions %%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif city == "Wynwood"
        Sh0 = 8e+3;
        P7 = @(t) 0;
        k_ratio = 2;
        k = k_ratio*Sh0;
        %k = Sh0;
    % Now the alpha will change: Miami beach = 3, Brickell =1.6, Homestead=??
        
        
    elseif city == "Brickell"
        P7 = @(t) 0;%0.20877977 + 0.05637451 * sin(2 * pi * t / 365) + 0.14470886 * cos(2 * pi * t / 365);
        Sh0 = 4e+4;
        k_ratio = 1;
        k = k_ratio*Sh0;
        
    elseif city == "Miami"
        P7 = @(t) 0;%0.20877977 + 0.05637451 * sin(2 * pi * t / 365) + 0.14470886 * cos(2 * pi * t / 365);
        Sh0 = 2.7e+6;
        k_ratio = 2.47/2.7;
        k = alpha*k_ratio*Sh0;
        
    end
    N_h=Sh0;
    v_h = 1/5;
    b_hm = 0.3;
    b_mh = 0.13;
    p = 0.05;
    mu_h = 1/(78*365);
    eta_h = 1/5;
    
    temp_fun = @(t) 2.91*1.25*sin(2*pi*t/365 + 3.7) + 25.91;

    eta_m = @(t)1/(4+exp(5.15-0.123*temp_fun(t)));

    b_m = @(t) (0.07544 + 0.00344*temp_fun(t));
    mu_m = @(t) 0.8692 - 0.1590*temp_fun(t) + 0.01116*(temp_fun(t)^2) - 0.0003408*(temp_fun(t)^3) + 3.809*(10^(-6))*(temp_fun(t)^4);
    eta_b = @(t) 0.0591*(-5.4 + 1.8*temp_fun(t) - 0.2124*temp_fun(t)^2 + (1.015/100)*(temp_fun(t)^3) - (1.515/10000)*temp_fun(t)^4);
    mu_L = @(t) 2.130 - 0.3797*temp_fun(t) + (0.02457*temp_fun(t)^2) - (0.0006778*temp_fun(t)^3) + 0.000006794*temp_fun(t)^4;
    eta_L = @(t) 0.00070067*(temp_fun(t)+273.15)*exp(13093*(1/298 - 1/(temp_fun(t)+273.15)))/(1+exp(28715*(1/304.6 - 1/(temp_fun(t)+273.15))));
    mu_l = @(t) mu_L(t); % Placeholder
    eta_l = @(t) eta_L(t); % Placeholder
    K =  alpha*k;
    LS0= @(t) K*(1-mu_m(t)*(eta_L(t)+mu_L(t))/(eta_L(t)*eta_b(t)));
    Sm0 = @(t) LS0(t)*eta_L(t)/mu_m(t);
    mu=1/7;
    expr1 = mu_h * (1 - q(1)) + v_h * (q(2) - q(1)) + f_ext(t-s, times, amps)*q(1)*(q(3)-1);
    disp(['Expr1 size: ', mat2str(size(expr1))]);
    expr2 = (eta_h + mu_h) * (1 - q(2)) + (b_m(t - s) * b_mult * b_hm * Sm0(t - s) / N_h) * (q(4) * q(2) - q(2)) + f_ext(t-s, times, amps)*q(2)*(q(3)-1);
    disp(['Expr2 size: ', mat2str(size(expr2))]);
    expr3 = f_ext(t - s, times, amps) * (q(3)^2 - q(3)) + (b_m(t - s) * b_mult * b_hm * Sm0(t - s) / N_h)*(q(4)*q(3)-q(3)) + mu * (1 - q(3));
    disp(['Expr3 size: ', mat2str(size(expr3))]);
    expr4 = mu_m(t - s) * (1 - q(4)) + eta_m(t-s) * (q(5) - q(4)) + f_ext(t-s, times, amps)*q(4)*(q(3)-1);
    disp(['Expr4 size: ', mat2str(size(expr4))]);
    expr5 = b_m(t - s) * b_mult * b_mh * (q(1) * q(5) - q(5)) + mu_m(t - s) * (1 - q(5)) + p * eta_b(t - s) * (1 - LS0(t - s) / K) * q(5) * (q(6) - 1) + f_ext(t-s, times, amps)*q(5)*(q(3)-1);
    disp(['Expr5 size: ', mat2str(size(expr5))]);
    expr6 = eta_l(t - s) * (q(5) - q(6)) + mu_l(t - s) * (1 - q(6)) + f_ext(t-s, times, amps)*q(6)*(q(3)-1);
    disp(['Expr6 size: ', mat2str(size(expr6))]);
    dqdt = [expr1; expr2; expr3; expr4; expr5; expr6];
end
function y = f_ext(t, times, amps)
    T = 365;
    tau = mod(t, T);
    y = 0; % Initialize outside loop
    for i = 1:length(times)
        if abs(tau - times(i)) < 0.5 % Simplified condition
            y = amps(i);
            break; % Exit once match is found
        end
    end
end

