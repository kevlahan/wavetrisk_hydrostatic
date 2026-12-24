% Plots the vertical temperature profile averaged over the sphere from the .csv file written by lonlat_to_3D.py
% (<run>_<season>.csv, e.g. SimpleJ5Z30_all.csv). The columns are the field names (Temperature, Velocity_Zonal,
% Velocity_Meridional, OMEGA, Vorticity, Ps, P/Ps, dz, ...); readtable turns P/Ps into P_Ps.

csv_file = 'SimpleJ5Z30_all.csv';

Data     = readtable(csv_file);
VarNames = Data.Properties.VariableNames;

T_Idx     = find(strcmp(VarNames, 'Temperature'));
u_Idx     = find(strcmp(VarNames, 'Velocity_Zonal'));
v_Idx     = find(strcmp(VarNames, 'Velocity_Meridional'));
OMEGA_Idx = find(strcmp(VarNames, 'OMEGA'));
vort_Idx  = find(strcmp(VarNames, 'Vorticity'));
Ps_Idx    = find(strcmp(VarNames, 'Ps'));
P_Ps_Idx  = find(strcmp(VarNames, 'P_Ps'));
dz_Idx    = find(strcmp(VarNames, 'dz'));
if isempty(T_Idx) || isempty(Ps_Idx) || isempty(P_Ps_Idx)
    error('%s: needs the columns Temperature, Ps and P/Ps', csv_file);
end

semilogy(Data{:,T_Idx},Data{:,P_Ps_Idx}.*Data{:,Ps_Idx},'r-','LineWidth',2)
grid on
set(gca, 'YDir','reverse')
xlabel('Temperature [K]'); ylabel('P [Pa]')
axis([120 340 1e3 1e5])
