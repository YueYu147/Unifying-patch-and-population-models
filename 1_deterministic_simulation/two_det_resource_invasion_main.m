clear all

clc

tic

n_sp=2;    %%% number of species
n=5;       %%% number of patches

e1=0.1505;   %%% resource conversion efficiency of species 1
e2=0.15;     %%% resource conversion efficiency of species 2
d=0.5;       %%% per-capita mortality rate shared by consumers (Appendix S1, Eq. S1.1)
a=0.5;       %%% resource supply turnover rate
R_0=20;      %%% half-saturation constant shared by consumers (Appendix S1, Eqs. S1.1-S1.2)
mu=10;       %%% maximum resource uptake rate in the Monod function
A_m=100;     %%% mean of the patch resource supply concentrations A_i

% h=0.3;   %%% (if spatially heterogeneous) variation in A
h=0;   %%% if spatially homogenous

A=A_m*ones(n,1)+h*A_m*(-2:2)';
%%% A_i in Eq. S1.2; offsets are for n = 5

dis_mode=0;  %%% dispersal, mI=mE=c;
% dis_mode=1;  %%% colonization, mI=c, mE=0;

perturb=1;   %%% 0 = no pulses; 1 = asynchronous pulses (tau and P in invasion_analysis_resource)

c1_tot=-3:0.02:1;   %%% log10(m_1) grid (main text Eq. 3)
c1_total=10.^c1_tot;   %%% m_1, per-capita dispersal rate of species 1

c2_tot=-3:0.02:1;   %%% log10(m_2) grid (main text Eq. 3)
c2_total=10.^c2_tot;   %%% m_2, per-capita dispersal rate of species 2

invasion_growth_1=nan(length(c1_tot), length(c2_tot));
invasion_growth_2=nan(length(c1_tot), length(c2_tot));

for c1_index=1:length(c1_tot)
    c1=c1_total(c1_index)

    parfor c2_index=1:length(c2_tot)
        c2=c2_total(c2_index);

        invasion_growth_1(c1_index, c2_index) = invasion_analysis_resource(n,c1,c2,e1,e2,d,a,A,mu,R_0, 1, dis_mode, perturb);
        invasion_growth_2(c1_index, c2_index) = invasion_analysis_resource(n,c1,c2,e1,e2,d,a,A,mu,R_0, 2, dis_mode, perturb);

    end

end

toc

valid = isfinite(invasion_growth_1) & isfinite(invasion_growth_2);
mask_1 = invasion_growth_1 > 1;
mask_2 = invasion_growth_2 > 1;

grade = nan(size(invasion_growth_1));
grade(valid & ~mask_1 &  mask_2) = -1;  % Only species 2 can invade
grade(valid &  mask_1 &  mask_2) =  0;  % Mutual invasion
grade(valid &  mask_1 & ~mask_2) =  1;  % Only species 1 can invade
%%%% Thus: coexist = 0, sp.1 wins = 1, sp.2 wins = -1


% plot coexistence based on mutual invasion analyses

subplot(1,3,3)
imagesc(c2_tot, c1_tot, grade)
set(gca,'YDir','normal')
colormap([255, 230, 150; 255 0 0; 255, 150, 230]/255);
clim([-1 1])
shading flat
axis square
hold on
xlim([-3 1])
ylim([-3 1])
xticks(-1:3)
yticks(-1:3)
line([-3 1],[-3 1],'Color','k','LineStyle','--','Linewidth',2)

% save tem_resource.mat
