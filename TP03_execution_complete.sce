// =========================================================================
// TP03 - Script principal de validation, transfert et generation des CSV
// Fichier : TP03_execution_complete.sce
// Commande de relance : GRAPHIQUES=%t; exec("TP03_execution_complete.sce", -1);
// =========================================================================
clear; clc;
ici = get_absolute_file_path("TP03_execution_complete.sce");
exec(ici + "TP03_fonctions_groupe.sci", -1);
if exists("GRAPHIQUES")==0 then GRAPHIQUES = %f; end
sortie = ici + "resultats_TP03" + filesep();
if ~isdir(sortie) then mkdir(sortie); end

// --- 1. TESTS UNITAIRES POISSON (Q2) ---
deff("y=f_zero(x)", "y=zeros(x)");
deff("y=f_deux(x)", "y=2*ones(x)");
for N = [4 10 20]
    [x, U, rho] = poisson1d(N, f_zero, 1, 3);
    assert_checktrue(norm(U - (1 + 2*x), %inf) < 1d-10);
    [x, U, rho] = poisson1d(N, f_deux, 0, 1);
    assert_checktrue(norm(U - (2*x - x.^2), %inf) < 1d-10);
end

// Transfert Q2 : u*(x) = 1 + 2*x + sin(2*pi*x) => f(x) = 4*pi^2*sin(2*pi*x), alpha=1, beta=3
deff("y=f_transfert(x)", "y=4*%pi^2*sin(2*%pi*x)");
[x_tr, U_tr, rho_tr] = poisson1d(20, f_transfert, 1, 3);
u_ex_tr = 1 + 2*x_tr + sin(2*%pi*x_tr);
csvWrite([x_tr, U_tr, u_ex_tr, U_tr - u_ex_tr], sortie + "poisson_transfert.csv");

// --- 2. CONVERGENCE POISSON (Q3-Q4) ---
deff("y=f_sin(x)", "y=%pi^2*sin(%pi*x)");
Ns = [20 40 80];
tab_poisson = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, rho] = poisson1d(N, f_sin, 0, 0);
    er = U - sin(%pi*x);
    tab_poisson(j, 1:4) = [N, 1/N, norm(er, %inf), sqrt(sum(er(2:N).^2)/N)];
    tab_poisson(j, 6) = rho;
end
tab_poisson(1:2, 5) = log(tab_poisson(1:2, 3) ./ tab_poisson(2:3, 3)) / log(2);
tab_poisson(3, 5) = %nan;
assert_checktrue(and(abs(tab_poisson(1:2, 5) - 2) < 0.01));
csvWrite(tab_poisson, sortie + "poisson_convergence.csv");

// --- 3. DIFFUSION FTCS : TESTS ET PROFILS (Q5-Q7) ---
[x4, U4, r4, H4, dt4] = chaleurFTCS(4, 0.4/16, 0.4, 0);
assert_checktrue(abs(U4(3) - 0.765685424949238) < 1d-12);

// Verification impulsion (0,0,1,0,0) et comparaison mise a jour en place
V0 = [0; 0; 1; 0; 0]; r = 0.4;
V1 = V0; V1(2:4) = V0(2:4) + r*(V0(1:3) - 2*V0(2:4) + V0(3:5));
V2 = V1; V2(2:4) = V1(2:4) + r*(V1(1:3) - 2*V1(2:4) + V1(3:5));
assert_checktrue(abs(V2(3) - 0.36) < 1d-12);

x20 = (0:20)'/20;
profils_c = [x20, sin(%pi*x20)];
for Tv = [0.025 0.05 0.1]
    [x, U, r, H, dt] = chaleurFTCS(20, Tv, 0.4, 0);
    assert_checktrue(min(U) >= -1d-14 & max(U) <= 1 + 1d-14);
    profils_c = [profils_c, U];
end
profils_c = [profils_c, exp(-%pi^2*0.1)*sin(%pi*x20)];
csvWrite(profils_c, sortie + "chaleur_profils.csv");

// --- 4. INSTABILITE ET CONVERGENCE FTCS (Q8-Q9) ---
[xs, Us, rs, Hs, dts] = chaleurFTCS(20, 0.1, 0.4, 1d-6);
[xi, Ui, ri, Hi, dti] = chaleurFTCS(20, 0.1, 0.6, 1d-6);
csvWrite(Hs, sortie + "FTCS_stable.csv");
csvWrite(Hi, sortie + "FTCS_instable.csv");

tab_chaleur = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, r, H, dt] = chaleurFTCS(N, 0.1, 0.4, 0);
    er = norm(U - exp(-%pi^2*0.1)*sin(%pi*x), %inf);
    tab_chaleur(j, 1:5) = [N, 1/N, r, dt, er];
end
tab_chaleur(1:2, 6) = log(tab_chaleur(1:2, 5) ./ tab_chaleur(2:3, 5)) / log(2);
tab_chaleur(3, 6) = %nan;
csvWrite(tab_chaleur, sortie + "chaleur_convergence.csv");

// --- 5. MODULE ONDES : TESTS, CONVERGENCE, TRANSFERT ET CFL (Q11-Q14) ---
deff("y=mode1(x)", "y=sin(%pi*x)");
deff("y=g_zero(x)", "y=zeros(x)");
[xw4, Uw4, nuw4, Hw4, dtw4, Ww4] = ondes1d(4, 0.2, 0.8, mode1);
assert_checktrue(abs(Uw4(3) - 0.812548339959390) < 1d-12);
[xw0, Uw0, nuw0, Hw0, dtw0, Ww0] = ondes1d(4, 0.2, 0.8, g_zero);
assert_checktrue(max(abs(Ww0)) == 0 & and(size(Ww0) == [5, 2]));

tab_ondes = zeros(3, 6);
for j = 1:3
    N = Ns(j);
    [x, U, nu, H, dt, W] = ondes1d(N, 0.4, 0.8, mode1);
    er = norm(U - cos(%pi*0.4)*sin(%pi*x), %inf);
    tab_ondes(j, 1:5) = [N, 1/N, dt, nu, er];
end
tab_ondes(1:2, 6) = log(tab_ondes(1:2, 5) ./ tab_ondes(2:3, 5)) / log(2);
tab_ondes(3, 6) = %nan;
csvWrite(tab_ondes, sortie + "ondes_convergence.csv");

// Transfert Q13 : impulsion centree en x0 = 0.4 => rencontre bord gauche a t = 0.28
deff("y=pulse04(x)", "y=max(1 - ((x - 0.4)/0.12).^2, 0).^3");
x200 = (0:200)'/200;
prof_p04 = [x200, pulse04(x200)];
err_p04 = [];
for Tv = [0.05 0.1 0.15 0.2 0.28]
    [x, U, nu, H, dt, W] = ondes1d(200, Tv, 0.8, pulse04);
    ex_p = 0.5*(pulse04(x200 - Tv) + pulse04(x200 + Tv));
    prof_p04 = [prof_p04, U];
    err_p04 = [err_p04; Tv, norm(U - ex_p, %inf)];
end
csvWrite(prof_p04, sortie + "ondes_impulsion_transfert_x04.csv");
csvWrite(err_p04, sortie + "ondes_impulsion_transfert_erreur.csv");

// Contre-exemple CFL Q14
deff("y=modepert(x)", "y=sin(%pi*x) + 1d-6*sin(39*%pi*x)");
[x, U, nus, Hos, dtos, W] = ondes1d(40, 1.0, 0.8, modepert);
[x, U, nui, Hoi, dtoi, W] = ondes1d(40, 1.0, 1.1, modepert);
csvWrite(Hos, sortie + "ondes_stable.csv");
csvWrite(Hoi, sortie + "ondes_instable.csv");

mprintf("TP03_GROUPE_EXECUTION_OK : Tous les tests et CSV sont generes.\n");
