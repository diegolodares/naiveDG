%
% Checks that we are obtaining the correct residuals for the
% Manusol_test_SA
% 


SAneg = true;

x = -pi:0.01:pi;

rho     = 2 + 0.1 .* sin(x);
drho_dx = 0.1 * cos(x);

u     = rho - 1;
du_dx = drho_dx;

v     = 2 * rho - 4;
dv_dx = 2 * drho_dx;

w     = -3 * rho + 5;
dw_dx = -3 * drho_dx;

nu     = 0.1 .* cos(x) + 2 * (~SAneg);
dnu_dx = -0.1 .* sin(x);

dx_dt = -2 * pi;

drho_dt   = drho_dx .* dx_dt;
drhou_dt  = (rho .* du_dx + u .* drho_dx) .* dx_dt;
drhov_dt  = (rho .* dv_dx + v .* drho_dx) .* dx_dt;
drhow_dt  = (rho .* dw_dx + w .* drho_dx) .* dx_dt;
dE_dt     = 2. * rho .* drho_dx .* dx_dt;
drhonu_dt = (rho .* dnu_dx + nu .* drho_dx) .* dx_dt;

% the abs value of residuals we should see on console
res = [maxabs(drho_dt), maxabs(drhou_dt), maxabs(drhov_dt), maxabs(drhow_dt), maxabs(dE_dt), maxabs(drhonu_dt)]

function f = maxabs(x)
    f = max(abs(x));
end