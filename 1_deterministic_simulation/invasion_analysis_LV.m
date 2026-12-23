function invasion_growth = invasion_analysis_LV(n, r, K, d1, d2, c1, c2, invader, dis_mode, perturb)

% dis_mode=0;  %%% dispersal, mI=mE=c;
% dis_mode=1;  %%% colonization, mI=c, mE=0;
% c1 and c2 correspond to m_1 and m_2 (main text Eq. 3).
% perturb=1 enables asynchronous pulse perturbations (main text Eq. 4).

n_sp=2;
tau=1;               %%% time between successive pulses; each patch is hit every n*tau
tspan=[0 tau];
options=[];
final_time=1e3;      %%% number of intervals of length tau in each preparatory stage
P=0.4;               %%% fraction removed from the disturbed patch; survival is 1-P


if invader == 2

    y0=[ones(n,1);zeros(n,1)];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%  equilibrium of sp.1  %%%%%%%%

    for i=1:final_time

        [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);   %%% ode simulation
        y0=y(length(t),:);   %%% resulting state as the initial condition for the subsequent timestep

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);   %%% i_q in Eq. 4, with q = i
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);

        end 

    end


    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%  equilibrium distribution of sp.2  %%%

    y0(n+1:2*n)=0.005*sum(K)/n;

    for i=1:final_time

        [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);   %%% ode simulation
        y0=y(length(t),:);

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);

        end 

        y0(n+1:2*n)=y0(n+1:2*n)*(0.005*sum(K)/n)/sum(y0(n+1:2*n));

    end

    y0_equilibrium=sum(y0(n+1:2*n));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%  invasion analysis of sp.2  %%%%%%%

    for i=1:n

        [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);   %%% ode simulation
        y0=y(length(t),:);

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);


        end 

    end

    invasion_growth=sum(y0(n+1:2*n))/y0_equilibrium;

end





if invader == 1

    y0=[zeros(n,1);ones(n,1)];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%  equilibrium of sp.2  %%%%%%%%

    for i=1:final_time

        [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);   %%% ode simulation
        y0=y(length(t),:);   %%% resulting state as the initial condition for the subsequent timestep

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);


        end 

    end


    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%  equilibrium distribution of sp.1  %%%

    y0(1:n)=0.005*sum(K)/n;

    for i=1:final_time

        [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);   %%% ode simulation
        y0=y(length(t),:);

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);


        end 

        y0(1:n)=y0(1:n)*(0.005*sum(K)/n)/sum(y0(1:n));

    end

    y0_equilibrium=sum(y0(1:n));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%  invasion analysis of sp.1  %%%%%%%

    for i=1:n

        [t,y]=ode45('det_LV_ode',tspan,y0,options,n_sp,n,r,K,d1,d2,c1,c2,dis_mode);   %%% ode simulation
        y0=y(length(t),:);

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);


        end 

    end

    invasion_growth=sum(y0(1:n))/y0_equilibrium;

end






end
