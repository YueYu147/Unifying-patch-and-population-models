% Two-patch metapopulation size trajectories (Eqs. 5 and 6)

clear all %#ok<CLALL>

clc

tic

n_sp=1;   %%% number of species
n=2;      %%% number of patches

r_m=1;    %%% intrinsic growth rate, the same in both patches
K_m=15;   %%% mean carrying capacity
d1=0;     %%% no background mortality
d2=0;     %%% unused in the single-species model

c1_total=[1 0];   %%% with dispersal & without dispersal
c2=0;             %%% unused in the single-species model
dis_mode=0;       %%% dispersal, mI=mE=c

P=0.4;            %%% fraction removed from the disturbed patch (Eq. 4)
tau=1;            %%% time between successive pulses
n_pulses=10;      %%% number of intervals in each scenario
n_samples=101;    %%% samples per interval, including both endpoints

tspan=linspace(0,tau,n_samples);
options=odeset('RelTol',1e-9,'AbsTol',1e-11);

% Biomass(time, patch or total, dispersal treatment, scenario)
Biomass=nan(1+n_pulses*n_samples,n+1,length(c1_total),2);
Time=nan(size(Biomass,1),2);

% Scenario order: 1 = TEM_pulse, 2 = SPA (no pulses)

for sce=1:2

    if sce == 1
        h=0;     %%% identical carrying capacities
    else
        h=0.2;   %%% different carrying capacities: K1=18, K2=12
    end
    
    K=K_m*ones(n,1)+h*K_m*[1; -1];
    r=r_m*ones(n,1);

    for c1_index=1:length(c1_total)
        c1=c1_total(c1_index);
        y0=K;   %%% both treatments start at the local no-dispersal equilibria
        Time(1,sce)=0;
        Biomass(1,1:n,c1_index,sce)=y0';
        last_row=1;

        for i=1:n_pulses

            [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);
            rows=last_row+(1:n_samples-1);
            Time(rows,sce)=(i-1)*tau+t(2:end);
            Biomass(rows,1:n,c1_index,sce)=y(2:end,:);
            last_row=rows(end);
            y0=y(end,:)';   %%% initial state for the next interval

            if sce == 1
                pulse_patch=1+mod(i-1,n);   %%% disturb patches 1, 2, 1, ...
                y0(pulse_patch)=y0(pulse_patch)*(1-P);
                last_row=last_row+1;
                Time(last_row,sce)=i*tau;   %%% same time just before and after a pulse
                Biomass(last_row,1:n,c1_index,sce)=y0';
            end

        end

    end

end

Biomass(:,n+1,:,:)=sum(Biomass(:,1:n,:,:),2);

toc


% Plot 
color=[0 0 0; 220 20 20]/255;
line_style={'--',':','-'};
line_width=[2 2 4];

figure('Color','w','Position',[100 100 1040 410])
layout=tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

for sce=1:2

    ax(sce)=nexttile; %#ok<SAGROW>
    rows=find(~isnan(Time(:,sce)));
    x=Time(rows,sce);

    if sce == 1
        x=x/tau;   %%% integer values are pulse times
    end

    hold on

    for i=1:n+1   %%% patch 1, patch 2, then plot the totals on top
        for c1_index=1:length(c1_total)
            lines(i,c1_index)=plot(x,Biomass(rows,i,c1_index,sce), ...
                line_style{i},'Color',color(c1_index,:),'LineWidth',line_width(i)); %#ok<SAGROW>
        end
    end

    hold off

    if sce == 1
        title('Temporal perturbations')
        xlabel('Perturbation number')
        ylabel('Population size')
        xticks(0:2:n_pulses)
        xlim([0 n_pulses])
        lgd=legend(lines(:),{'Dispersal: patch 1','Dispersal: patch 2', ...
            'Dispersal: total','No dispersal: patch 1', ...
            'No dispersal: patch 2','No dispersal: total'}, ...
            'Box','off','NumColumns',2,'Orientation','vertical');
        lgd.Layout.Tile='south';

    elseif sce == 2

        title('Spatial heterogeneity')
        xlabel('Time')
        xlim([0 n_pulses*tau])

    end

    set(gca,'FontSize',11,'TickDir','out','Box','off','YGrid','on','GridAlpha',0.12)

    axis square

end

linkaxes(ax,'y')
biomass_range=[min(Biomass(:)) max(Biomass(:))];
margin=0.05*diff(biomass_range);
ylim(ax(1),[max(0,biomass_range(1)-margin) biomass_range(2)+margin])

% output_base=fullfile(fileparts(mfilename('fullpath')),'two_patch_trajectories');
% exportgraphics(layout,[output_base '.png'],'Resolution',600)
% exportgraphics(layout,[output_base '.pdf'],'ContentType','vector')
