function dydt = dem_LV_dispersal(t,y,flag,n,n_sp,c1,c2,dis_mode)
% Between-event dispersal (Appendix S1, Section S3); births and deaths are handled by the caller.
% c1 and c2 correspond to m_1 and m_2 (main text Eq. 3).

if dis_mode==0  %%% dispersal
    mI1=c1;mE1=c1;
    mI2=c2;mE2=c2;
elseif dis_mode==1  %%% colonization
    mI1=c1; mE1=0;
    mI2=c2;mE2=0;
end

if n_sp==1

    N1 = y(1:n);
    dN1dt=mI1*(sum(N1)-N1)/(n-1)-mE1*N1;
    dydt=dN1dt;

elseif n_sp==2

    N1 = y(1:n);
    N2 = y(n+1:2*n);
    dN1dt=mI1*(sum(N1)-N1)/(n-1)-mE1*N1;
    dN2dt=mI2*(sum(N2)-N2)/(n-1)-mE2*N2;
    dydt=[dN1dt;dN2dt];

end

end
