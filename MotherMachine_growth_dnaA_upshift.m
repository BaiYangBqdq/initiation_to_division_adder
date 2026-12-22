  close all ;
clear all ;

lambdalist = 0.2;
DTlist = round(log(2)./lambdalist * 60);
% Clist =  round(0.625*((0.28+0.99*lambdalist)./lambdalist)*60);
% Clist =  round(2/3*((0.28+0.99*lambdalist)./lambdalist)*60);
Clist = round((log(2)./lambdalist*60).*(0.8801*lambdalist+0.2375));
alpha_m = 0.28;       beta_m=0.99;      m0 = 1;
mi=m0/log(2)*(alpha_m+beta_m*lambdalist).*exp(-alpha_m-beta_m*lambdalist);
md=m0/log(2)*(0.28+0.99*lambdalist);
dVidlist = md-mi;

alist = 17;
auto_corr_list = 0;
shift_up = 1.5;

%%

for ir = 1:length(DTlist)

tic;

    C(1).Vi1 = [];
    C(1).Vi2 = [];
    C(1).dVi = [];
    C(1).Ti1 = [];
    C(1).Ti2 = [];
    C(1).dTi = [];

    C(1).Vd1 = [];
    C(1).Vd2 = [];
    C(1).dVd = [];
    C(1).Td1 = [];
    C(1).Td2 = [];
    C(1).dTd = [];

    C(1).dVid = [];
    C(1).dTid = [];


    for rep = 1:2000
    %% global parameters

    DT = DTlist(ir) ; % doubling rate (min)
    TT = 3000 ; % total calculation time (min)
    TC = 2000; % time of dnaA upshift
    dt = 1 ; % calculation time step (min)

    gamma0 = log(2)/DT ; % cell mass growth rate (min^-1)
    epsilon_A = 0.1;
    epsilon_V = 0.1;
    epsilon_id = 0.1;
    auto_corr = auto_corr_list(ir);

    gamma = gamma0*(epsilon_V * randn(1)+1);
    Cperiod = round((log(2)./gamma).*(0.8801*gamma*60+0.2375));

    % Cperiod = Clist(ir);
    alpha0 = alist(ir)*gamma*60;
    % alpha0 = alist(ir)*lambdalist(ir);

    datAn = 250 ; % dnaA binding site on datA
    Chns = 150 ; % number of hns binding to each chromosome

    DNAlength = ceil(Cperiod/dt) ; % DNA length is set to fix V fork = 1 ;
    dVidc0 = dVidlist(ir);


    %% initial condition
    DNAcopy = ones(1,DNAlength); % starting DNAcopy = 1 ;
    DNAcopy(1,1) = 1 ;
    DNA = 1;
    alpha = alpha0;

    Nd = 1 ; % copy number of datA
    nrep = 1 ; % number of DNA replication. starting from 1, not 0
    V = 5 ; % initial cell mass
    A = 1 ; % initial dnaA protein
    nd = 1;

    Abox = Nd*datAn + sum(DNAcopy(1:round(0.8*Cperiod/dt)))/numel(DNAcopy(1:round(0.8*Cperiod/dt)))*Chns;
    % Abox = Nd*datAn + DNA*Chns;

    rpt = NaN(1,ceil(TT/DT)+20) ; % DNA replication time
    tert = NaN(1,ceil(TT/DT)+20)  ; % DNA termination time
    divt =  NaN(1,ceil(TT/DT)+20)  ; % division time
    Prep = NaN(1,ceil(TT/DT)+20)  ; % position of DNA replication  
    Vi =  NaN(1,ceil(TT/DT)+20)  ; % initiation mass
    Vt =  NaN(1,ceil(TT/DT)+20)  ; % termination mass
    Vd =  NaN(1,ceil(TT/DT)+20)  ; % division mass

    % gammalist =  NaN(1,ceil(TT/DT)+20)  ; % growth rate
    Aboxlist =  NaN(1,ceil(TT/DT)+20) ; % threshold at initiation
    dVid_set =  NaN(1,ceil(TT/DT)+20) ; %
    dVid_set(1) =  dVidc0 ; %
    OriC =  NaN(1,ceil(TT/DT)+20) ; % 
    Num =  NaN(1,ceil(TT/DT)+20) ; % 
    % gamma = gamma0;


    OriC(1) = 1;
    Num(1) = 1; % cell number

    div_mass = [inf];

    %% main loop simulation

    for t = 1 : TT/dt

        if t==TC/dt
            alpha0 = alpha0*shift_up;
            alpha = alpha0;
        end

        DNA = sum(DNAcopy)/DNAlength ;
        Nd = DNAcopy(1); % copy number of datA site
        A = A + alpha*V*dt;
        V = V + gamma*V*dt ;
    %     Abox = Nd*datAn + DNA*Chns;
        Abox = Nd*datAn + sum(DNAcopy(1:round(0.8*Cperiod/dt)))/numel(DNAcopy(1:round(0.8*Cperiod/dt)))*Chns;

        % check new replication initiation condition
        if A>Abox  
            nrep = nrep +1; % replication number +1
            Prep(nrep) = 1 ; % generate new replication position
            rpt(nrep) = t*dt; % replication time +dt
            Vi(nrep) = V; % note initiation mass
    %         gammalist(nrep) = gamma; % 
    %         gamma = gamma0*(epsilon_V * randn(1)+1);
    %         gamma = gamma0;
            alpha = alpha0*(epsilon_A * randn(1)+1);
            dVid_set(nrep) = (1-auto_corr)*dVidc0 + auto_corr*dVid_set(nrep-1) + dVidc0*(epsilon_id * randn(1));
            OriC(nrep) = DNAcopy(1);
            div_mass(nrep) = Vi(nrep) + dVid_set(nrep)*OriC(nrep);

        end
        % DNA replication
        for f = 1 : length(Prep) 
            if Prep(f) <= Cperiod/dt
                DNAcopy(Prep(f)) = DNAcopy(Prep(f))*2 ; % all DNA replicates
                Prep(f) = Prep(f) +1 ; % replication position moves
            else if Prep(f) > Cperiod/dt % DNA replication terminates
                Prep(f) = NaN ;   
                tert(nrep) = t*dt ; % DNA termination time
                Vt(nrep) = V/DNAcopy(end) ; % termination mass
                end
            end
        end

        % Division
        if any(V >= div_mass) 
            nd = nd +1;
            Vd(nd) = V;
            Num(nd) = Num(nd-1)*2;
            divt(nd) = t*dt;
            div_mass(V>div_mass) = inf;

        end

    end


    %% arrange data
    % OpC = OriC(nrep)/Num(nd)*2;
    % OriC = OriC(10:nd-1);
    % Num = Num(10:nd-1);

    Vi1 = Vi(10:nd-1)./OriC(10:nd-1);
    Vi2 = Vi(11:nd)./OriC(11:nd);
    dVi = 2*Vi2-Vi1;
    Ti1 = rpt(10:nd-1);
    Ti2 = rpt(11:nd);
    dTi = Ti2-Ti1;

    Vd1 = Vd(10:nd-1)./Num(10:nd-1)*2;
    Vd2 = Vd(11:nd)./Num(11:nd)*2;
    dVd = Vd2*2-Vd1;
    Td1 = divt(10:nd-1);
    Td2 = divt(11:nd);
    dTd = Td2-Td1;

    dVid = Vd1 - Vi1;
    dTid = divt(10:nd-1) - rpt(10:nd-1);


    C(rep).Vi1 = Vi1;
    C(rep).Vi2 = Vi2;
    C(rep).dVi = dVi;
    C(rep).Ti1 = Ti1;
    C(rep).Ti2 = Ti2;
    C(rep).dTi = dTi;

    C(rep).Vd1 = Vd1;
    C(rep).Vd2 = Vd2;
    C(rep).dVd = dVd;
    C(rep).Td1 = Td1;
    C(rep).Td2 = Td2;
    C(rep).dTd = dTd;

    C(rep).dVid = dVid;
    C(rep).dTid = dTid ;

    end

    toc;

end
%% plot dynamics
load MM_exp_data.mat

%% plot dynamics
figure;
subplot(1,2,1)
for rep = 1:length(C)
    plot((C(rep).Td1-(TT-1000))/60, C(rep).Vd1,'b.'); hold on
    plot((C(rep).Ti1-(TT-1000))/60, C(rep).Vi1,'r.'); hold on
end
plot(MM_exp_data_Td,MM_exp_data_Vd/5,'ko','linewidth',2);
plot(MM_exp_data_Ti,MM_exp_data_Vi/6,'ko','linewidth',2);
% xlim([TT-800 TT]);
xlim([-10 10]);
xlabel('Time (hr)');
ylabel('V');
set(gca,'fontsize',14);



subplot(1,2,2)
yyaxis left
for rep = 1:length(C)
    plot((C(rep).Ti1-(TT-1000))/60, C(rep).dVid,'b.'); hold on
end
ylim([0 0.5]);
ylabel('\Delta V_id')
yyaxis right
for rep = 1:length(C)
    plot((C(rep).Ti1-(TT-1000))/60, C(rep).dTid,'r.'); hold on
end
% xlim([TT-800 TT]);
ylabel('C+D')
xlim([-10 10]);
xlabel('Time (hr)');
set(gca,'fontsize',14);


%% plot correlations during dynamics
All_Td1 = [C.Td1];
All_Vd1 = [C.Vd1];
All_dVd = [C.dVd];

All_Ti1 = [C.Ti1];
All_Vi1 = [C.Vi1];
All_dVid = [C.dVid];
All_dTid = [C.dTid];

%% pre-shift adder plots
ind_pre_d = All_Td1<TC;
norm_Vd1 = All_Vd1(ind_pre_d)/mean(All_Vd1(ind_pre_d));
norm_dVd = All_dVd(ind_pre_d)/mean(All_dVd(ind_pre_d));
ind_pre_i = All_Ti1<TC;
norm_Vi1 = All_Vi1(ind_pre_i)/mean(All_Vi1(ind_pre_i));
norm_dVid = All_dVid(ind_pre_i)/mean(All_dVid(ind_pre_i));
norm_dTid = All_dTid(ind_pre_i)/mean(All_dTid(ind_pre_i));



figure('position',[100 100 900 300]);
bin = 0.5:0.05:1.5;

subplot(1,3,1);
scatter(norm_Vd1, norm_dVd,10,'filled'); hold on
xlabel('rescaled Vd');
ylabel('rescaled dVd');
xlim([0.5 1.5]);
ylim([0.5 1.5]);

disc = discretize(norm_Vd1,bin);
mean_dVd = nan(size(bin));   std_dVd = nan(size(bin));
for i = 1:length(bin)
    mean_dVd(i) = mean(norm_dVd(disc==i));
    std_dVd(i) = std(norm_dVd(disc==i));
end
plot(bin,mean_dVd,'ro-','linewidth',2);
pdd=polyfit(norm_Vd1,norm_dVd,1);
sldd = pdd(1); 

subplot(1,3,2);
scatter(norm_Vi1, norm_dVid,10,'filled'); hold on
xlabel('rescaled Vi');
ylabel('rescaled dVid');
xlim([0.5 1.5]);
ylim([0.5 1.5]);

disc = discretize(norm_Vi1,bin);
mean_dVid = nan(size(bin));   std_dVid = nan(size(bin));
for i = 1:length(bin)
    mean_dVid(i) = mean(norm_dVid(disc==i));
    std_dVid(i) = std(norm_dVid(disc==i));
end
plot(bin,mean_dVid,'ro-','linewidth',2);
pid=polyfit(norm_Vi1,norm_dVid,1);
slid = pid(1); 

subplot(1,3,3);
scatter(norm_Vi1, norm_dTid,10,'filled'); hold on
xlabel('rescaled Vi');
ylabel('rescaled dTid');
xlim([0.5 1.5]);
ylim([0.5 1.5]);

disc = discretize(norm_Vi1,bin);
mean_dTid = nan(size(bin));   std_dTid = nan(size(bin));
for i = 1:length(bin)
    mean_dTid(i) = mean(norm_dTid(disc==i));
    std_dTid(i) = std(norm_dTid(disc==i));
end
plot(bin,mean_dTid,'ro-','linewidth',2);
pTid=polyfit(norm_Vi1,norm_dTid,1);
slTid = pTid(1); 


%% dynamic plot
list_60min_bin = [0 1400:60:3000];
ind_60min_bin_Td1 = discretize(All_Td1,list_60min_bin);
ind_60min_bin_Ti1 = discretize(All_Ti1,list_60min_bin);
dyn_sldd = nan(size(list_60min_bin));
dyn_slid = nan(size(list_60min_bin));
dyn_slTid = nan(size(list_60min_bin));

for i = 1:length(list_60min_bin)
    norm_Vd1 = All_Vd1(ind_60min_bin_Td1==i)/mean(All_Vd1(ind_60min_bin_Td1==i));
    norm_dVd = All_dVd(ind_60min_bin_Td1==i)/mean(All_dVd(ind_60min_bin_Td1==i));
    pdd=polyfit(norm_Vd1,norm_dVd,1);
    dyn_sldd(i) = pdd(1); 
    norm_Vi1 = All_Vi1(ind_60min_bin_Ti1==i)/mean(All_Vi1(ind_60min_bin_Ti1==i));
    norm_dVid = All_dVid(ind_60min_bin_Ti1==i)/mean(All_dVid(ind_60min_bin_Ti1==i));
    norm_dTid = All_dTid(ind_60min_bin_Ti1==i)/mean(All_dTid(ind_60min_bin_Ti1==i));
    pid=polyfit(norm_Vi1,norm_dVid,1);
    dyn_slid(i) = pid(1); 
    pTid=polyfit(norm_Vi1,norm_dTid,1);
    dyn_slTid(i) = pTid(1); 
end


figure;
plot(list_60min_bin/60-TC/60, dyn_sldd,'o-','LineWidth',2); hold on
plot(list_60min_bin/60-TC/60, dyn_slid,'o-','LineWidth',2);
plot(list_60min_bin/60-TC/60, dyn_slTid,'o-','LineWidth',2);
plot([-10 10], [0 0],'k--','LineWidth',2);
legend('DD adder','ID adder','ID timer');
xlabel('Time (hr)');
ylabel('slope');
xlim([-10 10]);
ylim([-1 1]);
set(gca,'fontsize',14);

