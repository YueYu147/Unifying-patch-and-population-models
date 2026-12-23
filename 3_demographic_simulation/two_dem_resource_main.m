clear all
clc

tic

d=0.5;      %%% shared per-capita consumer mortality (Appendix S1, Eq. S1.1)
a=1;        %%% resource turnover rate (Appendix S1, Eq. S1.2)
R_0=50;     %%% shared half-saturation constant (Appendix S1, Eqs. S1.1-S1.2)
mu=10;      %%% maximum resource uptake rate in the Monod function
A_m=300;    %%% mean of the patch resource supply concentrations A_i
gamma=1;    %%% rate multiplier; set to 1 for the manuscript simulations
e1=0.18;    %%% e_1, resource conversion efficiency of species 1 (Eq. S1.1)
e2=0.15;    %%% e_2, resource conversion efficiency of species 2


% dispersal
dis_mode=0;
loopnum=100;    %%% independent replicate runs per dispersal-rate pair (Appendix S1, Section S3)
max_time=100;   %%% model-time threshold for final abundance; no post-threshold sampling phase
c_tot=-5:0.5:2;   %%% log10 dispersal-rate grid shared by both species (main text Eq. 3)
c1_total=10.^c_tot;   %%% m_1, per-capita dispersal rate of species 1
c2_total=10.^c_tot;   %%% m_2, per-capita dispersal rate of species 2

% % colonization
% dis_mode=1;
% loopnum=100;
% max_time=200;
% valid_num=1;
% c_tot=-4:0.2:-1;
% c1_total=10.^c_tot;
% c2_total=10.^c_tot;

n=5;
h=0;   %%% TEM_dem: homogeneous resource supply; use h=0.3 for SPA_TEM_dem

A=A_m*ones(n,1)+h*A_m*(-2:2)';  %%% A_i in Eq. S1.2; offsets are for n = 5
options=[];

State_Output=nan(length(c1_total),length(c2_total), loopnum, 2);
event_num=zeros(length(c1_total),length(c2_total), loopnum);
real_time=zeros(length(c1_total),length(c2_total), loopnum);


for loop=1:loopnum
    loop

    for c1_index=1:length(c_tot)
        c1=c1_total(c1_index)

        parfor c2_index=1:length(c_tot)
            c2=c2_total(c2_index);

            state=[ones(n,2) A];

            tot_time=0;
            tot_num=0;

            %%%%%%%%%% max_time %%%%%%%%%%

            while tot_time<max_time

                N1=state(:,1);
                N2=state(:,2);
                R=state(:,3);
                growth1=gamma*N1.*e1*mu.*R./(R_0+R);
                growth2=gamma*N2.*e2*mu.*R./(R_0+R);
                death1=gamma*N1*d;
                death2=gamma*N2*d;
                propen=[growth1; growth2; death1; death2];

                time_rand=unifrnd(0, 1, 4*n, 1);
                event_waits=abs(log(time_rand)./propen);   %%% candidate waiting times
                [next_event_time, minindex]=min(event_waits);

                tspan=[0 next_event_time];
                y0=[state(:,1); state(:,2); state(:,3)];
                [t,y]=ode45('dem_resource_dispersal',tspan,y0,options,n,2,c1,c2,a,A,mu,R_0,gamma,dis_mode);
                state(:,1)=y(length(t),1:n)';
                state(:,2)=y(length(t),n+1:2*n)';
                state(:,3)=y(length(t),2*n+1:3*n)';

                state_change=zeros(n, 3);  %% initial value

                if minindex<=n
                    state_change(minindex,1)=1;
                elseif minindex>n && minindex<=2*n
                    state_change(minindex-n,2)=1;
                elseif minindex>2*n && minindex<=3*n
                    state_change(minindex-2*n,1)=-1;
                elseif minindex>3*n && minindex<=4*n
                    state_change(minindex-3*n,2)=-1;
                end

                state=state+state_change;
                state(state<0)=0;

                tot_num=tot_num+1;
                tot_time=tot_time+next_event_time;

                if next_event_time==Inf  %% which means all Ns = 0
                    break
                end

            end

            real_time(c1_index, c2_index, loop)=tot_time;
            event_num(c1_index, c2_index, loop)=tot_num;

            if tot_time>=max_time
                output=[sum(state(:,1)),sum(state(:,2))];
                State_Output(c1_index, c2_index, loop, :) = output;
            end
        end

    end
end

toc

%%%%%% Plot 

grade_all=State_Output(:,:,:,1)./(State_Output(:,:,:,1)+State_Output(:,:,:,2));
grade=mean(grade_all,3);
c1_tot=c_tot;
c2_tot=c_tot;

colors=[255, 230, 150; 255 0 0; 255, 150, 230]/255;

num_colors = 256; 
my_colormap = zeros(num_colors, 3);

my_colormap(1:round(0.1*num_colors), :) = repmat(colors(1, :), round(0.1*num_colors), 1);
my_colormap(round(0.1*num_colors)+1:round(0.9*num_colors), :) = repmat(colors(2, :), round(0.9*num_colors)-round(0.1*num_colors), 1);
my_colormap(round(0.9*num_colors)+1:end, :) = repmat(colors(3, :), num_colors-round(0.9*num_colors), 1);

min_value = min(grade, [], 'all'); 
max_value = max(grade, [], 'all');

start_idx = round(min_value * num_colors) + 1;
end_idx = round(max_value  * num_colors);

start_idx = max(1, start_idx);
end_idx = min(num_colors, end_idx);

gca=pcolor(c2_tot, c1_tot, grade);
set(gca, 'LineStyle','none');
% shading interp;
grid off
colormap(my_colormap(start_idx:end_idx, :));
line([-5,3],[-5,3],'linestyle','--','color','k');
