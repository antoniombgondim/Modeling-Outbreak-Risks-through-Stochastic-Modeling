city = ["Miami"];
t0 = 0;
tf = 2000;
b_mult = linspace(0,1,10);
alphas=[.8,.9,1,1.2];

% Define parameters (example values, adjust as needed)
numCols = length(city);  % Number of cities
numRows = length(b_mult);  % Number of b_mult values
array = cell(numCols, numRows);

% Create a single figure for all subplots
figure('Name', sprintf('Plots for %s - All K multiplier levels', char(city(1))), 'NumberTitle', 'off', 'Position', [0, 0, 1600, 400]);        
% Set up tiled layout with 1 row and 4 columns for the 4 alpha values
tiledlayout(1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');

for i = 1:numCols
    for k = 1:length(alphas)
        alpha = alphas(k);
        
        % Create subplot for each alpha value
        nexttile;
        hold on;
        
        for j = 1:numRows
            solver = sol(t0, tf, b_mult(j), alpha, city(i));  % Access city(i) with parentheses for string array
            time = tf - solver(:,1);
            time_index = find(time <= 365*2);
            
            time = time(time_index);
            cases = solver(time_index, 2);
            
            if alpha <= .8
                plot(time, min(cases,1), 'DisplayName', sprintf('$b_{mult}$=%.2f', b_mult(j)));
            else
                plot(time, min(cases,1), 'DisplayName', sprintf('$b_{mult}$=%.2f', b_mult(j)));
            end
        end
        
        hold off;
        xlabel('$\tau$', 'Interpreter', 'latex');
        ylabel('$P_{extinction}(\tau)$', 'Interpreter', 'latex');
        title(sprintf('K multiplier value %.2f', alpha));
        legend('Interpreter', 'latex', 'Location', 'northeastoutside', 'FontSize', 5);
    end   
end

% Function Definitions
function solver = sol(t0, tf, b_mult,alpha,city)
    yeah = @(s, q) model(s,q,b_mult,alpha,city,tf);
    [s, q] = ode15s(yeah, linspace(t0,tf,tf-t0+1), [0; 0; 0; 0; 0]);
    solver = [s, q];
end

function dqdt = model(s,q,b_mult,alpha,city,t)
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
        k = k_ratio*Sh0;
        
    end
    N_h=Sh0;
    v_h = 1/4;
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
    K = @(t) alpha*k;
    LS0= @(t) K(t)*(1-mu_m(t)*(eta_L(t)+mu_L(t))/(eta_L(t)*eta_b(t)));
    Sm0 = @(t) LS0(t)*eta_L(t)/mu_m(t);
    dqdt = -[
    -mu_h * (1 - q(1)) - v_h * (q(2) - q(1));
    -(eta_h + mu_h) * (1 - q(2)) - (b_m(t-s)*b_mult * b_hm * Sm0(t-s) / N_h) * (q(3) * q(2) - q(2));
    -mu_m(t-s) * (1 - q(3)) - eta_m(t-s) * (q(4) - q(3));
    -b_m(t-s)*b_mult * b_mh * (q(1) * q(4) - q(4)) - mu_m(t-s) * (1 - q(4)) - p * eta_b(t-s) * (1 - LS0(t-s) / K(t-s)) * q(4) * (q(5) - 1);
    -eta_l(t-s) * (q(4) - q(5)) - mu_l(t-s) * (1 - q(5))]; 

end
