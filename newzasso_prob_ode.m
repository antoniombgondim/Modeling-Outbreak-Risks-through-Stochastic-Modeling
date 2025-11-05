city = ["Miami Beach", "Wynwood", "Brickell"];
t0 = 0;
tf = 5000;
b_mult = [1,2];

% Define parameters (example values, adjust as needed)
numCols = length(city);  % Number of cities
numRows = length(b_mult);  % Number of b_mult values
  % Example city array
array = cell(numCols, numRows);
for i = 1:numCols
    % Create a new figure for each city
    figure('Name', sprintf('Plots for %s', char(city(i))), 'NumberTitle', 'off');
    
    % Set up tiled layout with 1 row and 5 columns for the 5 subplots
    tiledlayout(1, 5, 'Padding', 'compact', 'TileSpacing', 'compact');

    % First subplot: P^1
    nexttile;
    hold on;
    for j = 1:numRows
        solver = sol(t0, tf, b_mult(j), city(i));  % Access city(i) with parentheses for string array
        time= tf-solver(:,1);
       % if i==1
        %    time_index = find(time>=1556 & time<=1935);
        %elseif i==2
         %   time_index = find(time>=1231 & time<=1589);
        %else
         %   time_index = find(time>=468 & time<=830);
        %end
        %time= time(time_index);
        %time = time - 365*int16(min(time)/365);
        %cases=solver(time_index,2);
        %plot(time, 1-round(cases,5),'DisplayName',sprintf('$b_{mult}$=%.2f', b_mult(j)));
        plot(time, solver(:,2),'DisplayName',sprintf('$b_{mult}$=%.2f', b_mult(j)));
    end
    hold off;
    xlabel('$\tau$', 'Interpreter', 'latex');
    ylabel('$P_{outbreak}(\tau)$', 'Interpreter', 'latex');
    title(sprintf('%s', char(city(i))));
    legend('Interpreter', 'latex', 'Location', 'best', 'FontSize', 5);

  

    % Fourth subplot: P^5
    

   
end

% Function Definitions
function solver = sol(t0, tf, b_mult,city)
    yeah = @(s, q) model(s,q,b_mult,city,tf);
    [s, q] = ode15s(yeah, [t0 tf], [0; 0; 0; 0; 0]);
    solver = [s, q];
end

function dqdt = model(s,q,b_mult, city,t)
    % Reuse the parameters from the main section, or pass them as inputs if needed
    if city=="Miami Beach"
        Sh0 = 8.1e+4;
        P7 = 0;%@(t) 0.19671585 + 0.02564263 * sin(2 * pi * t / 365) + 0.0678024 * cos(2 * pi * t / 365);% Anonymous function for Miami Beach precipitation index P7
        k_ratio = .7;
        %k_ratio = 1;
        k = k_ratio*Sh0;
        alpha = 2.95;
        
%%%%%%%%%%%%%%%%% Initial Conditions %%%%%%%%%%%%%%%%%%%%%%%%%%%
    elseif city == "Wynwood"
        Sh0 = 8e+3;
        P7 = 0;%@(t) 0.20877977 + 0.05637451 * sin(2 * pi * t / 365) + 0.14470886 * cos(2 * pi * t / 365);
        k_ratio = 1.75;
        k = k_ratio*Sh0;
        %k = Sh0;
    % Now the alpha will change: Miami beach = 3, Brickell =1.6, Homestead=??
        alpha = 2.2;
        
    else
        P7 = 0;%@(t) 0.20877977 + 0.05637451 * sin(2 * pi * t / 365) + 0.14470886 * cos(2 * pi * t / 365);
        Sh0 = 4.1e+4;
        k_ratio = 1;
        k = k_ratio*Sh0;
        alpha = 1.4;
    end
    N_h=Sh0;
    v_h = 1/4;
    b_hm = 0.3;
    b_mh = 0.13;
    p = 0.12;
    mu_h = 1/(78*365);
    eta_h = 1/4;
    eta_m = 1/4;
    temp_fun = @(t) 2.91*1.25*sin(2*pi*(t)/365 + 3.7) + 25.91;
    b_m = @(t) (0.0943 + 0.0043*temp_fun(t)) / 2.7;
    mu_m = @(t) 0.8692 - 0.1590*temp_fun(t) + 0.01116*(temp_fun(t)^2) - 0.0003408*(temp_fun(t)^3) + 3.809*(10^(-6))*(temp_fun(t)^4);
    eta_b = @(t) 0.0591*(-5.4 + 1.8*temp_fun(t) - 0.2124*temp_fun(t)^2 + (1.015/100)*(temp_fun(t)^3) - (1.515/10000)*temp_fun(t)^4);
    mu_L = @(t) 2.130 - 0.3797*temp_fun(t) + (0.02457*temp_fun(t)^2) - (0.0006778*temp_fun(t)^3) + 0.000006794*temp_fun(t)^4;
    eta_L = @(t) 0.00070067*(temp_fun(t)+273.15)*exp(13093*(1/298 - 1/(temp_fun(t)+273.15)))/(1+exp(28715*(1/304.6 - 1/(temp_fun(t)+273.15))));
    mu_l = @(t) mu_L(t); % Placeholder
    eta_l = @(t) eta_L(t); % Placeholder
    K = @(t) k * (1 + alpha * P7(t));
    LS0= @(t) K(t)*(1-mu_m(t)*(eta_L(t)+mu_L(t))/(eta_L(t)*eta_b(t)));
    Sm0 = @(t) LS0(t)*eta_L(t)/mu_m(t);
    dqdt = -[
    -mu_h * (1 - q(1)) - v_h * (q(2) - q(1));
    -(eta_h + mu_h) * (1 - q(2)) - (b_m(t-s)*b_mult * b_hm * Sm0(t-s) / N_h) * (q(3) * q(2) - q(2));
    -mu_m(t-s) * (1 - q(3)) - eta_m * (q(4) - q(3));
    -b_m(t-s)*b_mult * b_mh * (q(1) * q(4) - q(4)) - mu_m(t-s) * (1 - q(4)) - p * eta_b(t-s) * (1 - LS0(t-s) / K(t-s)) * q(4) * (q(5) - 1);
    -eta_l(t-s) * (q(4) - q(5)) - mu_l(t-s) * (1 - q(5))]; % TEM ALGUMA COISA ERRADA NESSE VETOR. CORRIGIR!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

end
