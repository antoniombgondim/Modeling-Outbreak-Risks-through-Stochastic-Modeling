% Continuous-Time Markov Chain Model (CTMC)
%%%%%%%%%%%%%%%% Model parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%
b_h = 53/(2000*365); %humans bithrate
mu_h = 1/(78*365); %humans deathrate
v_h = 1/4; %1/Intrinsic incubation period (in days) 3-4 days
eta_m = 1/4; % 1/Extrinsic incubation period 2-6 days
eta_h = 1/4; % 1/Mean viremic period (in days) 3-4 days
temp_fun = @(t) 2.91*1.25*sin(2*pi*(t+59)/365 + 3.7)+25.91; % Miami fitted temperature
b_m = @(t) (0.0943 + 0.0043*temp_fun(t))/2.7;
b_mh = 0.13;
b_hm = 0.3;
mu_m = @(t) 0.8692 - 0.1590*temp_fun(t) + 0.01116*(temp_fun(t)^2) -0.0003408*(temp_fun(t)^3)+3.809*(10^(-6))*(temp_fun(t)^4);
eta_b = @(t) 0.0591*(-5.4 + 1.8*temp_fun(t) - 0.2124*temp_fun(t)^2 + (1.015/100)*(temp_fun(t)^3) - (1.515/10000)*temp_fun(t)^4);
mu_L = @(t) 2.130 - 0.3797*temp_fun(t) + (0.02457*temp_fun(t)^2) - (0.0006778*temp_fun(t)^3) + 0.000006794*temp_fun(t)^4;
eta_L = @(t) 1/(0.004173*temp_fun(t)-0.007629);
p = .126;
bite = ones(1,10);
outbreaks = cell(3,2,2);
azim=.1; % Originalmente estava a = 0.4
% Miami Beach, Brickell
[beta_mh, beta_hm] = deal(.13,.3);
for city = ["Brickell"]
    if city == "Miami Beach"
        k_ratio=.95;
        Sh0 = 8e+4;
        k=Sh0*k_ratio;
        alpha = 3;
        P7 = @(t) 0.19671585 - 0.02564263 * sin(2 * pi * t / 365) - 0.0678024 * cos(2 * pi * t / 365);% Precipitation in Miami Beach
        K = @(t) k * (1 + alpha * P7(t));
        

    elseif city == "Wynwood"
        Sh0 = 8e+3;
        k_ratio=1.95;
        k=Sh0*k_ratio;
        alpha = 2.9;
        P7 = @(t) 0.20877977 - 0.05637451 * sin(2 * pi * t / 365) - 0.14470886 * cos(2 * pi * t / 365);% Precipitation index Miami International Airport
        K = @(t) k * (1 + alpha * P7(t));
        


    else 
        P7 = @(t) 0.20877977 - 0.05637451 * sin(2 * pi * t / 365) - 0.14470886 * cos(2 * pi * t / 365);% Precipitation index Miami International Airport
        Sh0 = 4e+4;
        k=Sh0;
        alpha = 2.3;
        K = @(t) k * (1 + alpha * P7(t));
        % here, k_ratio is one, due to Linking trap data.. paper, where the
        % carrying capacity ratio is fixed to one in Brickell, and comparatively it is
        % fitted the remaning ratios for the other cities resulting in the
        % k_ratios seen above
    end

    

    for i = [1,5]
        for t0 = [0,250]
            Eh0 = 0;
            Ih0 = i;
            Ah0 = 0;
            Rh0 = 0;
            Em0 = 0;
            Im0 = 0;
            LI0 = 0;
            LS0 = K(t0)*(1 - mu_m(t0)*(eta_L(t0) + mu_L(t0)) / (eta_L(t0)*eta_b(t0)));
            Sm0 = LS0*eta_L(t0)/mu_m(t0);
            Nh0 = Sh0 + Ih0 + Eh0 + Rh0;
            if t0==0
                tm = 150 + t0;
            else 
                tm=150+t0;
            end

            
            outbreak = ones(1,length(bite));
            figure;
            hold on
            for k = 1:length(bite)
                clear t Sh Eh Ih Ah Rh Sm Em Im LI LS Nh a0 a1 a2 a3 a4 a5 a6 a7 a8 a9 a10 a11 a12 a13 a14 a15 a16 a17 a18 a19 a20 a161 a91
                t(1) = t0;
                [Sh(1), Eh(1), Ih(1), Ah(1), Rh(1), Sm(1), Em(1), Im(1), LI(1), LS(1), Nh(1)] = deal(Sh0, Eh0, Ih0, Ah0, Rh0, Sm0, Em0, Im0, LI0, LS0, Nh0);
                j = 1;

                while Ih(j) >= 0 && t(j) < tm && Ah(j) >= 0 && Eh(j) >= 0 && Em(j) >= 0 && Im(j) >= 0 && LI(j) >= 0 && LS(j) >= 0
                    u = unifrnd(0, 1e-1); % SE DER ERRO, POR u~ unifrnd(0,1e-3)!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                    a0 = mu_h*Nh(j);
                    a1 = mu_h*Sh(j);
                    a2 = bite(k)*b_m(j)*beta_mh*Im(j)*Sh(j)/Nh0;
                    a3 = (1 - azim)*v_h*Eh(j);
                    a4 = azim*v_h*Eh(j);
                    a5 = mu_h*Eh(j);
                    a6 = mu_h*Ah(j);
                    a7 = mu_h*Ih(j);
                    a8 = mu_h*Rh(j);
                    a9 = eta_h*Ih(j);
                    a91 = eta_h*Ah(j);
                    a10 = eta_L(t(j))*LS(j);
                    a11 = bite(k)*b_m(t(j))*beta_hm*(Ih(j) + Ah(j))*Sm(j)/Nh0;
                    a12 = mu_m(t(j))*Sm(j);
                    a13 = mu_m(t(j))*Em(j);
                    a14 = mu_m(t(j))*Im(j);
                    a15 = eta_m*Em(j);
                    a16 = eta_L(t(j))*LI(j);
                    a161 = eta_L(t(j))*LS(j);
                    a17 = eta_b(t(j))*(1 - (LI(j) + LS(j)) / K(t(j)))*p*Im(j);
                    a18 = mu_L(t(j))*LI(j);
                    a19 = mu_L(t(j))*LS(j);
                    a20 = eta_b(t(j))*(1 - (LS(j) + LI(j)) / K(t(j)))*(Sm(j) + Em(j) + (1 - p)*Im(j));
                    a = a0 + a1 + a2 + a3 + a4 + a5 + a6 + a7 + a8 + a9 + a10 + a11 + a12 + a13 + a14 + a15 + a16 + a17 + a18 + a19 + a20 +a91;

                    u1 = unifrnd(0, .65e-1);
                    t(j+1) = t(j) - 4*log(u) / a;

                    %display(t(j+1));
                    
                
                        if u1<=a2/a  
                            display(t(j));
                        end
                        Sh(j+1)=Sh(j);
                        Eh(j+1)=Eh(j);
                        Nh(j+1)=Nh(j);
                        Ih(j+1)=Ih(j);
                        Ah(j+1)=Ah(j);
                        Rh(j+1)=Rh(j);
                        Sm(j+1)=Sm(j);
                        Em(j+1)=Em(j);
                        Im(j+1)=Im(j);
                        LI(j+1)=LI(j);
                        LS(j+1)=LS(j);

                        if u1 <= a2/a  % Sh -> Eh
                            Sh(j+1) = Sh(j) - 1;
                            Eh(j+1) = Eh(j) + 1;
                        elseif u1 <= a3/a & Eh(j)>0  % Eh -> Ih
                                Eh(j+1) = Eh(j) - 1;
                                Ih(j+1) = Ih(j) + 1;
                        elseif u1 <= a4/a  % Eh -> Ah
                                Eh(j+1) = Eh(j) - 1;
                                Ah(j+1) = Ah(j) + 1;
                        
                        elseif a5/a>=u1 % Eh->Eh-1
                            Eh(j+1)=Eh(j)-1;
      
                        elseif a9/a>=u1
                            Ih(j+1)=Ih(j)-1;
                            Rh(j+1)=Rh(j)+1;
                        elseif a7/a>=u1
                            Ih(j+1)=Ih(j)-1;
                         
                        elseif a91/a>=u1 %Ah
                            Ah(j+1)=Ah(j)-1;
                            Rh(j+1)=Rh(j)+1;
                        elseif a6/a>=u1
                            Ah(j+1)=Ah(j)-1;
                        
                        
                        elseif a11/a>=u1 %Sm
                            Sm(j+1)=Sm(j)-1;
                            Em(j+1)=Em(j)+1;

                        elseif a15/a>=u1 %Em
                            Em(j+1)=Em(j)-1;
                            Im(j+1)=Im(j)+1;
                        
                        elseif a12/a>=u
                            Sm(j+1)=Sm(j)-1;
                        
                
                        elseif a13/a>=u1
                            Em(j+1)=Em(j)-1;
                        
                        elseif a14/a>=u1 %Im
                            Im(j+1)=Im(j)-1;
                        elseif a17/a>=u1
                            
                            LI(j+1)=LI(j)+1;
                        
                        elseif a16/a>=u1 %LI->Im
                            Im(j+1)=Im(j)+1;
                            LI(j+1)=LI(j)-1;
                        elseif a18/a>=u1
                            LI(j+1)=LI(j)-1;


                        elseif a8/a>=u1 %Rh
                            Rh(j+1)=Rh(j)-1;
                        elseif u<=a1/a 
                            Sh(j+1)=Sh(j)-1;
                            Nh(j+1)=Nh(j)-1;
                        elseif u<=a0/a %Nh
                            Sh(j+1)=Sh(j)+1;
                            Nh(j+1)=Nh(j)+1;            
                       
                        
                        
                        
                
                        

                        
                
                        elseif a20/a>=u %LS birth
                            LS(j+1)=LS(j)+1;
                        
                        
                        
                        
                
                        elseif a161/a>=u %LS
                            Sm(j+1)=Sm(j)+1;
                            LS(j+1)=LS(j)-1;
                        elseif a19/a>=u
                            LS(j+1)=LS(j)-1;
                        
                
                        
                        end

                    j = j + 1;
                end

                
                plot(t, Ih + Ah);

                
            end
            
            legend(legendInfo, 'Location', 'best');
            xlabel('Days');
            ylabel('Infectious humans');
            hold off;
            % Add a plot title with city, initial infectious cases, and start day
            %plotTitle = sprintf('Number of Infectious humans for %s, with %d initial infectious cases, initialized at Day %d', city, i, t0);
            %title(plotTitle,'FontSize',8);
            
            % Save the figure as a PDF with a dynamic filename
            set(gcf, 'PaperPositionMode', 'auto'); % Ensure the saved PDF matches the on-screen size
            filename = sprintf('%s_(%d,0)_t0=%d_u1=.65e-1_ELSEIF.pdf', city, i, t0);
            print(filename, '-dpdf'); % Save the figure as a PDF
                if max(Ih+Ah)<=30
                    oubtbreak(k)=0;
                end
            df.t0 = 
        end
    end
end


