function invasion_growth = invasion_analysis_resource(n, c1, c2, e1, e2, d, a, A, mu, R_0, invader, dis_mode, perturb)

% dis_mode=0;  %%% dispersal, mI=mE=c;
% dis_mode=1;  %%% colonization, mI=c, mE=0;
% d and R_0 are the shared mortality rate and half-saturation constant (Appendix S1).
% c1 and c2 correspond to m_1 and m_2 (main text Eq. 3).
% perturb=1 enables asynchronous pulses on consumers only (main text Eq. 4).

n_sp=2;
tau=1;               %%% time between successive pulses; each patch is hit every n*tau
tspan=[0 tau];
options=[];
final_time=1e3;      %%% number of intervals of length tau in each preparatory stage
P=0.4;               %%% fraction of consumers removed; survival is 1-P
N_inv=0.01;          %%% target total biomass of the rare invader across all patches


if invader == 2

    y0=[ones(n,1);zeros(n,1);A];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%  equilibrium of sp.1  %%%%%%%%

    for i=1:final_time

        [t,y]=ode45('det_resource_ode',tspan,y0,options,n_sp,n,c1,c2,e1,e2,d,a,A,mu,R_0,dis_mode);   %%% ode simulation
        y0=y(length(t),:);   %%% resulting state as the initial condition for the subsequent timestep

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);   %%% i_q in Eq. 4, with q = i
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);

        end 

    end


    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%  equilibrium distribution of sp.2  %%%

    y0(n+1:2*n)=N_inv/n;   %%% start with the target biomass split evenly among patches

    for i=1:final_time

        [t,y]=ode45('det_resource_ode',tspan,y0,options,n_sp,n,c1,c2,e1,e2,d,a,A,mu,R_0,dis_mode);   %%% ode simulation
        y0=y(length(t),:);

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);

        end 

        % Restore the target total without changing the invader's spatial distribution.
        y0(n+1:2*n)=y0(n+1:2*n)*N_inv/sum(y0(n+1:2*n));

    end

    y0_equilibrium=sum(y0(n+1:2*n));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%  invasion analysis of sp.2  %%%%%%%

    for i=1:n

        [t,y]=ode45('det_resource_ode',tspan,y0,options,n_sp,n,c1,c2,e1,e2,d,a,A,mu,R_0,dis_mode);   %%% ode simulation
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

    y0=[zeros(n,1);ones(n,1);A];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%  equilibrium of sp.2  %%%%%%%%

    for i=1:final_time

        [t,y]=ode45('det_resource_ode',tspan,y0,options,n_sp,n,c1,c2,e1,e2,d,a,A,mu,R_0,dis_mode);   %%% ode simulation
        y0=y(length(t),:);   %%% resulting state as the initial condition for the subsequent timestep

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);


        end 

    end


    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%  equilibrium distribution of sp.1  %%%

    y0(1:n)=N_inv/n;   %%% start with the target biomass split evenly among patches

    for i=1:final_time

        [t,y]=ode45('det_resource_ode',tspan,y0,options,n_sp,n,c1,c2,e1,e2,d,a,A,mu,R_0,dis_mode);   %%% ode simulation
        y0=y(length(t),:);

        if perturb == 1
            pulse_patch = 1 + mod(i-1,n);
            y0(pulse_patch)=y0(pulse_patch)*(1-P);
            y0(pulse_patch+n)=y0(pulse_patch+n)*(1-P);


        end 

        % Restore the target total without changing the invader's spatial distribution.
        y0(1:n)=y0(1:n)*N_inv/sum(y0(1:n));

    end

    y0_equilibrium=sum(y0(1:n));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%  invasion analysis of sp.1  %%%%%%%

    for i=1:n

        [t,y]=ode45('det_resource_ode',tspan,y0,options,n_sp,n,c1,c2,e1,e2,d,a,A,mu,R_0,dis_mode);   %%% ode simulation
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
