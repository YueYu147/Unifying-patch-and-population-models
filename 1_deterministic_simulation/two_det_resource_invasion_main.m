clear all

clc

tic

n_sp=2;    %%% number of species
n=5;       %%% number of patches

e1=0.1505;   %%% resource conversion efficiency of species 1
e2=0.15;     %%% resource conversion efficiency of species 2
m=0.5;       %%% mortality rate 
a=0.5;       %%% resource supply turnover rate
K=20;        %%% half-saturation constant 
mu=10;       %%% maximum growth rate
A_m=100;     %%% mean of resource supply concentration

% h=0.3;   %%% (if spatially heterogeneous) variation in A
h=0;   %%% if spatially homogenous
ext_ratio=0.6;   %%% survival fraction after an asynchronous perturbation

A=A_m*ones(n,1)+h*A_m*(-2:2)';
%%% spatially heteogenous resource supply concentration, need to adjust if n \neq 5

dis_mode=0;  %%% dispersal, mI=mE=c;
% dis_mode=1;  %%% colonization, mI=c, mE=0;

perturb=1;

c1_tot=-3:0.02:1;    
c1_total=10.^c1_tot;   %%% dispersal rate of species 1

c2_tot=-3:0.02:1;
c2_total=10.^c2_tot;   %%% dispersal rate of species 2

invasion_growth_1=nan(length(c1_tot), length(c2_tot));
invasion_growth_2=nan(length(c1_tot), length(c2_tot));

for c1_index=1:length(c1_tot)
    c1=c1_total(c1_index)

    parfor c2_index=1:length(c2_tot)
        c2=c2_total(c2_index);

        invasion_growth_1(c1_index, c2_index) = invasion_analysis_resource(n,c1,c2,e1,e2,m,a,A,mu,K, 1, dis_mode, perturb);
        invasion_growth_2(c1_index, c2_index) = invasion_analysis_resource(n,c1,c2,e1,e2,m,a,A,mu,K, 2, dis_mode, perturb);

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