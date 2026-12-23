clear all
clc

tic

n_sp=2;    %%% number of species
n=5;       %%% number of patches
r_m=1;       %%% intrinsic growth rate
K_m=15;    %%% mean of carrying capacity

d1=0.1;    %%% mortality rate of species 1
d2=0.105;  %%% mortality rate of species 2

h=0.1;     %%% (if spatially heterogeneous) variation in K (and r)
% h=0;     %%% (if spatially homogenous)
P=0.4;   %%% fraction removed from the disturbed patch when pulses are enabled (Eq. 4)

K=K_m*ones(n,1)+h*K_m*(-2:2)';  
%%% spatially heteogenous carrying capacity, need to adjust if n \neq 5

r=r_m*ones(n,1)+h*0.8*r_m*(-2:2)'; 
% %%% (if) spatially heteogenous growth rate, need to adjust if n \neq 5

tau=1;   %%% time between pulses when enabled (Eq. 4); otherwise the integration interval
tspan=[0 tau];
options=[];

final_time=1e4;   %%% number of integration intervals of length tau

c1_tot=-1:0.2:3;   %%% log10(m_1) grid (main text Eq. 3)
c1_total=10.^c1_tot;   %%% m_1, per-capita dispersal rate of species 1

c2_tot=-1:0.2:3;   %%% log10(m_2) grid (main text Eq. 3)
c2_total=10.^c2_tot;   %%% m_2, per-capita dispersal rate of species 2

Biomass=nan(length(c1_tot), length(c2_tot), 2*n);   %%% biomass of each species on each patch

for c1_index=1:length(c1_tot)
    c1=c1_total(c1_index)

    parfor c2_index=1:length(c2_tot)
        c2=c2_total(c2_index);

        y0=ones(2*n,1);   %%% initial values, all N_ik=1

        for i=1:final_time

            dis_mode=0;  %%% dispersal, mI=mE=c;
            % dis_mode=1;  %%% colonization, mI=c, mE=0;

            [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);   %%% ode simulation
            y0=y(length(t),:);   %%% resulting state as the initial condition for the subsequent timestep

            if i==final_time
                Biomass(c1_index, c2_index, :)=y0;
            end

            % Optional asynchronous pulse (Eq. 4); disabled for SPA.
            % pulse_patch = 1 + mod(i-1,n);   %%% i_q, with q = i
            % y0(pulse_patch)=y0(pulse_patch)*(1-P);
            % y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);

        end

    end

end

toc


% plot coexistence based on relative abundance

Biomass_1=Biomass(:,:,1:5);
Biomass_2=Biomass(:,:,6:10);
Biomass_1_sum=sum(Biomass_1,3);
Biomass_2_sum=sum(Biomass_2,3);
grade=Biomass_1_sum./(Biomass_1_sum+Biomass_2_sum);  %%% N_1/(N_1+N_2)

subplot(3,3,6)
contourf(c2_tot, c1_tot, grade, [0, 0.1], 'LineStyle', 'none', 'FaceColor', [255, 247, 223]/255);
% [255, 230, 150]/255);
hold on
contourf(c2_tot, c1_tot, grade, [0.1, 0.9], 'LineStyle', 'none', 'FaceColor', [255 77 77]/255);
% [255 0 0]/255)
contourf(c2_tot, c1_tot, grade, [0.9, 1], 'LineStyle', 'none', 'FaceColor', [255, 223, 247]/255);
% [255, 150, 230]/255);
axis square
line([-3 1],[-3 1],'Color','k','LineStyle','--','Linewidth',2)


% plot coexistence based on absolute abundance

grade_ab = NaN(size(Biomass_1_sum));

both = Biomass_1_sum > 1e-6 & Biomass_2_sum > 1e-6;
only_1 = Biomass_1_sum > 1e-6 & Biomass_2_sum <= 1e-6;
only_2 = Biomass_1_sum <= 1e-6 & Biomass_2_sum > 1e-6;

grade_ab(both) = 0.5;
grade_ab(only_1) = 1;
grade_ab(only_2) = 0;

subplot(3,3,9)
contourf(c2_tot, c1_tot, grade_ab, [0, 0.25], 'LineStyle', 'none', 'FaceColor', [255, 247, 223]/255);
hold on
contourf(c2_tot, c1_tot, grade_ab, [0.25, 0.75], 'LineStyle', 'none', 'FaceColor', [255 77 77]/255);
contourf(c2_tot, c1_tot, grade_ab, [0.75, 1], 'LineStyle', 'none', 'FaceColor', [255, 223, 247]/255);
axis square
line([-3 1],[-3 1],'Color','k','LineStyle','--','Linewidth',2)
