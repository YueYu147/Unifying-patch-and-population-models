clear all
clc

tic

e=0.15;
d=0.5;      %%% shared per-capita consumer mortality (Appendix S1, Eq. S1.1)
a=1;        %%% resource turnover rate (Appendix S1, Eq. S1.2)
R_0=50;     %%% shared half-saturation constant (Appendix S1, Eqs. S1.1-S1.2)
mu=10;      %%% maximum resource uptake rate in the Monod function
A_m=300;    %%% mean of the patch resource supply concentrations A_i
gamma=1;    %%% rate multiplier; set to 1 for the manuscript simulations
e1=0.15;    %%% e_1, resource conversion efficiency (Eq. S1.1)


% dispersal
dis_mode=0;
loopnum=1000;   %%% independent replicate runs per dispersal rate (Appendix S1, Section S3)
max_time=100;   %%% burn-in threshold in model time units, not an event count
valid_num=1e3;   %%% post-burn-in birth/death events per run; record total abundance after each event
c_tot=-5:0.5:2;   %%% log10(m_1) grid (main text Eq. 3)
c_total=10.^c_tot;   %%% m_1, per-capita dispersal rate

% % colonization
% dis_mode=1;
% loopnum=100;
% max_time=200;
% valid_num=1;
% c_tot=-5:0.5:-1;
% c_total=10.^c_tot;

n=5;
h=0;   %%% TEM_dem: homogeneous resource supply; use h=0.3 for SPA_TEM_dem

A=A_m*ones(n,1)+h*A_m*(-2:2)';  %%% A_i in Eq. S1.2; offsets are for n = 5
options=[];
c2=0;

State_Output=nan(length(c_total), loopnum);
event_num=zeros(length(c_total), loopnum);
real_time=zeros(length(c_total), loopnum);


for loop=1:loopnum
    loop

    parfor c_index=1:length(c_tot)  
        c=c_total(c_index);

        state=[ones(n,1) A];

        tot_time=0;
        tot_num=0;

        %%%%%%%%%% max_time %%%%%%%%%%

        while tot_time<max_time

            N1=state(:,1);
            R=state(:,2);
            growth=gamma*N1.*e1*mu.*R./(R_0+R);
            death=gamma*N1*d;
            propen=[growth; death];

            time_rand=unifrnd(0, 1, 2*n, 1);
            event_waits=abs(log(time_rand)./propen);   %%% candidate waiting times
            [next_event_time, minindex]=min(event_waits);

            tspan=[0 next_event_time];
            y0=[state(:,1); state(:,2);];
            [t,y]=ode45('dem_resource_dispersal',tspan,y0,options,n,1,c,c2,a,A,mu,R_0,gamma,dis_mode);
            state(:,1)=y(length(t),1:n)';
            state(:,2)=y(length(t),n+1:2*n)';

            state_change=zeros(n, 2);  %% initial value

            if minindex<=n
                state_change(minindex,1)=1;
            elseif minindex>n
                state_change(minindex-n,1)=-1;
            end

            state=state+state_change;
            state(state<0)=0;

            tot_num=tot_num+1;
            tot_time=tot_time+next_event_time;

            if next_event_time==Inf  %% which means all Ns = 0
                break
            end

        end

        real_time(c_index, loop)=tot_time;
        event_num(c_index, loop)=tot_num;


        %%%%%%%%%% valid_num %%%%%%%%%%
        
        num2=0;
        state_valid=zeros(valid_num, 1);

        while num2<valid_num

           N1=state(:,1);
            R=state(:,2);
            growth=gamma*N1.*e1*mu.*R./(R_0+R);
            death=gamma*N1*d;
            propen=[growth; death];

            time_rand=unifrnd(0, 1, 2*n, 1);
            event_waits=abs(log(time_rand)./propen);
            [next_event_time, minindex]=min(event_waits);

            tspan=[0 next_event_time];
            y0=[state(:,1);state(:,2)];
            [t,y]=ode45('dem_resource_dispersal',tspan,y0,options,n,1,c,c2,a,A,mu,R_0,gamma,dis_mode);
            state(:,1)=y(length(t),1:n)';
            state(:,2)=y(length(t),n+1:2*n)';

            state_change=zeros(n, 2);  %% initial value

            if minindex<=n
                state_change(minindex,1)=1;
            elseif minindex>n
                state_change(minindex-n,1)=-1;
            end

            state=state+state_change;
            state(state<0)=0;

            num2=num2+1;
            state_valid(num2)=sum(state(:,1));

            real_time(c_index, loop)=real_time(c_index, loop)+next_event_time;

            if next_event_time==Inf  %% which means all Ns = 0
                break
            end

        end

        state_valid_mean=mean(state_valid);
        State_Output(c_index, loop) = state_valid_mean;
    end

end

toc

%%%%% Plot 

q25 = prctile(State_Output, 25, 2);
q75 = prctile(State_Output, 75, 2);
Biomass_mean=mean(State_Output,2);

pf=fill([c_tot,fliplr(c_tot)],[q25',fliplr(q75')],[239 191 189]/255);
pf.EdgeColor = 'none';
hold on
plot(c_tot, Biomass_mean, 'LineWidth', 2, 'Color', [210 107 102]/255, 'MarkerSize', 6);
% plot(c_tot, Biomass_mean, 'LineWidth', 2, 'Color', [68 153 69]/255, 'MarkerSize', 6);
xlim([-5 2])
xticks(-5:2)
