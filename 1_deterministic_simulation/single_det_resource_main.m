clear all
clc

tic

n_sp=1;   %%% number of species
n=5;      %%% number of patches

e1=0.15;  %%% resource conversion efficiency of species 1
e2=0.15;  %%% resource conversion efficiency of species 2 (by default)
d=0.5;    %%% per-capita mortality rate shared by consumers (Appendix S1, Eq. S1.1)
a=0.5;    %%% resource supply turnover rate
R_0=20;   %%% half-saturation constant shared by consumers (Appendix S1, Eqs. S1.1-S1.2)
mu=10;    %%% maximum resource uptake rate in the Monod function
A_m=100;  %%% mean of the patch resource supply concentrations A_i

c1_tot=-5:0.2:2;   %%% log10(m_1), the dispersal-rate grid (main text Eq. 3)
c1_total=10.^c1_tot;   %%% m_1, per-capita dispersal rate of species 1
c2=0;   %%% m_2, unused in the single-species model

P=0.4;   %%% fraction of consumers removed; survival is 1-P (main text Eq. 4)
tau=1;   %%% time between successive pulses; each patch is hit every n*tau (Eq. 4)
tspan=[0 tau];
options=[];

final_time=1e4;   %%% number of integration intervals of length tau

dis_mode=0;  %%% dispersal, mI=mE=c;
% dis_mode=1;  %%% colonization, mI=c, mE=0;

Biomass=nan(3, length(c1_tot));   %%% biomass of species on each patch

% Scenario order: 1 = TEM_pulse, 2 = SPA (no pulses), 3 = SPA_TEM_pulse.
for sce=1:3

    if sce == 2 || sce == 3
        h=0.3;   %%% (if spatially heterogeneous) variation in A
    elseif sce == 1
        h=0;     %%% if spatially homogenous
    end


    parfor c1_index=1:length(c1_tot)
        c1=c1_total(c1_index);

        A=A_m*ones(n,1)+h*A_m*(-2:2)';
        %%% A_i in Eq. S1.2; offsets are for n = 5
        y0=[ones(n,1); A];
        %%% initial values, all N_i=1, R=A (resource levels = supply concentration A)

        for i=1:final_time

            [t,y]=ode45('det_resource_ode',tspan,y0,options,n_sp,n,c1,c2,e1,e2,d,a,A,mu,R_0,dis_mode);   %%% ode simulation
            y0=y(length(t),:);    %%% resulting state as the initial condition for the subsequent timestep

            if i==final_time   %%% record before the final pulse in pulse scenarios
                Biomass(sce, c1_index)=sum(y0(1:5));
            end

            if sce == 1 || sce == 3
                pulse_patch = 1 + mod(i-1,n);   %%% i_q in Eq. 4, with q = i
                y0(pulse_patch)=y0(pulse_patch)*(1-P);   %%% resource R_i is unchanged by the pulse
            end
        end

    end

end


toc

% plot Figure S1

Biomass_stan=nan(3, length(c1_tot));   %%% change in metapopulation size

for sce=1:3
    for c1_index=1:length(c1_tot)
        Biomass_stan(sce,:)=Biomass(sce,:)-Biomass(sce,1);
    end
end

color=[210 107 102; 83 120 172; 68 153 69; 0 18 25]/255;

for sce=1:3
    plot(c1_tot, Biomass_stan(sce,:),...
        '-', "Color", color(sce,:), "LineWidth", 2)
    xticks(-3:1)
    xlim([-3 1])
    hold on
end
plot(c1_tot, Biomass_stan(1,:)+Biomass_stan(2,:), "o",...
    'MarkerSize',4,...
    'MarkerEdgeColor', color(4,:),...
    'Linewidth', 1)
hold off
legend('1','2','3','1+2')
