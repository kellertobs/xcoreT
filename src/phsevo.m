%*****  PHASE FRACTION EVOLUTION  *****************************************

tic;

%***  update entropy density

% entropy advection rates and fluxes
[advn_Sx,qz_advn_Sx,qx_advn_Sx] = advect(X.*sx,Ux(2:end-1,:),Wx(:,2:end-1),h,{ADVN,''},[1,2],BCA);
[advn_Sm,qz_advn_Sm,qx_advn_Sm] = advect(M.*sm,Um(2:end-1,:),Wm(:,2:end-1),h,{ADVN,''},[1,2],BCA);

% phase diffusion rates and fluxes
[diff_ST,qz_dffn_ST,qx_dffn_ST] = diffus(T    ,kT.*rho.*cP./TK,h,[1,2],BCD);
[diff_Sm,qz_dffn_Sm,qx_dffn_Sm] = diffus(m.*sm,ke.*rho          ,h,[1,2],BCD);
[diff_Sx,qz_dffn_Sx,qx_dffn_Sx] = diffus(x.*sx,ke.*rho          ,h,[1,2],BCD);

diff_S    =    diff_ST +    diff_Sm +    diff_Sx;
qz_dffn_S = qz_dffn_ST + qz_dffn_Sm + qz_dffn_Sx;
qx_dffn_S = qx_dffn_ST + qx_dffn_Sm + qx_dffn_Sx;

% boundary cooling rate
switch cooling_mode
    case 'radiative'
        tautop = abs(sum((Tbnd(1)-T(:)).*rho(:).*cP(:).*topshape(:).*h^2)./sum(5.67e-8.*TK(1,:).^4.*h))*atmos_blanket; % radiative cooling
        taubot = abs(sum((Tbnd(2)-T(:)).*rho(:).*cP(:).*botshape(:).*h^2)./sum(4.*(Tbnd(2)-T(1,:))./Lbnd.*h));

    case 'conductive'
        tautop = abs(sum((Tbnd(1)-T(:)).*rho(:).*cP(:).*topshape(:).*h^2)./sum(4.*(Tbnd(1)-T(1,:))./Lbnd.*h));
        taubot = abs(sum((Tbnd(2)-T(:)).*rho(:).*cP(:).*botshape(:).*h^2)./sum(4.*(Tbnd(2)-T(1,:))./Lbnd.*h));
end
bnd_S = 0*S;
if ~isnan(Tbnd(1)); bnd_S = bnd_S + (Tbnd(1)-T).*rho.*cP./TK./(tautop + dt).*topshape; end
if ~isnan(Tbnd(2)); bnd_S = bnd_S + (Tbnd(2)-T).*rho.*cP./TK./(taubot + dt).*botshape; end

% total rates of change
dSdt  = - advn_Sx - advn_Sm + diff_S + bnd_S;

% residual of phase density evolution
res_S = (a1*S-a2*So-a3*Soo) - (b1*dSdt + b2*dSdto + b3*dSdtoo)*dt;

% semi-implicit update of entropy density
upd_S = - alpha*res_S/a1;
S     = S + upd_S;
s     = S./rho;

% get temperature from entropy
[Tp,~ ] = StoT(Tp,s,0*Pt,cat(3,m,x,0.*x),[cP;cP;cP],[aT;aT;aT],[bPm;bPx;bPx],cat(3,rhom0,rhox0,rhox0),[Dsm;0;0],T0,P0);
[T ,si] = StoT(T,s,   Pt,cat(3,m,x,0.*x),[cP;cP;cP],[aT;aT;aT],[bPm;bPx;bPx],cat(3,rhom0,rhox0,rhox0),[Dsm;0;0],T0,P0);
TK      = T+273.15;
sm      = si(:,:,1);  sx  = si(:,:,2);

%***  update phase fraction densities

% phase advection rates and fluxes
[advn_X,qz_advn_X,qx_advn_X] = advect(X,Ux(2:end-1,:),Wx(:,2:end-1),h,{ADVN,''},[1,2],BCA);
[advn_M,qz_advn_M,qx_advn_M] = advect(M,Um(2:end-1,:),Wm(:,2:end-1),h,{ADVN,''},[1,2],BCA);
advn_rho = advn_X+advn_M;

% phase diffusion rates and fluxes
[diff_X,qz_dffn_X,qx_dffn_X] = diffus(x,ke.*rho,h,[1,2],BCD);
[diff_M,qz_dffn_M,qx_dffn_M] = diffus(m,ke.*rho,h,[1,2],BCD);

% boundary phase change rate
Gx  = (xq-x).*rho./(taurct + 3*dt);

% total rates of change
dXdt  = - advn_X + diff_X + Gx;

% residual of phase density evolution
res_X = (a1*X-a2*Xo-a3*Xoo) - (b1*dXdt + b2*dXdto + b3*dXdtoo)*dt;

% semi-implicit update of phase fraction densities
upd_X = - alpha*res_X/a1;
X     = X + upd_X;
X     = max(rho.*eps,min(rho.*(1-eps), X ));
M     = rho - X;

% update phase fractions
x     = X./rho; 
m     = M./rho;

% record timing
XEtime = XEtime + toc;
