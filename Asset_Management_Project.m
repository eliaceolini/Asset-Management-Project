%% Preliminary measures 
clear all
close all
clc 


%% Loading of data
Returns_date_matrix = readtable("TotalReturn.csv"); 

% Elimination of duplicates 
Returns_date_matrix.Date = datetime(Returns_date_matrix.Date, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss''Z''');
[~, idx_first] = unique(Returns_date_matrix.Date, 'stable');
Returns_date_matrix_clean = Returns_date_matrix(idx_first, :);

% Group-specific returns selection 
G3S.tickers = ["TKO_N", "PGR_N", "HON_OQ", "MCK_N", "HRL_N", "WM_N"]; % G3S is the name of the macro-structure to access important data and variables
n_stocks = length(G3S.tickers);
n_days = length(table2array(Returns_date_matrix_clean(:,2)));
G3S.returns = zeros(n_days, n_stocks); 
for i = 1:n_stocks
    G3S.returns(:,i) = Returns_date_matrix_clean{:,G3S.tickers(1,i)} / 100; % Percentage-removed 
end

% Returns plot
figure
hold on
for i=1:n_stocks
    plot(Returns_date_matrix_clean.Date ,G3S.returns(:,i))
end
title('Daily returns plot')
xlabel('Date')
ylabel('Daily returns')
grid on
legend("TKO_N", "PGR_N", "HON_OQ", "MCK_N", "HRL_N", "WM_N")
hold off


%% 2) Covariance and mean estimations

% Historic correlation and covariance calculation
G3S.cov.hist.cov_mat = cov(G3S.returns) * 252; % Annualized
[G3S.cov.hist.sigma, G3S.cov.hist.corr_mat] = cov2corr(G3S.cov.hist.cov_mat); 
G3S.cov.hist.var = G3S.cov.hist.sigma .^2; 

% Average rho calculation
tmp = 0;
for i = 1:n_stocks-1
    for j = i+1:n_stocks;
        tmp = tmp + G3S.cov.hist.corr_mat(i,j);
    end
end
G3S.cov.hist.rho_mean = tmp / ((n_stocks*(n_stocks-1))/2);

% Constant-correlation correlation and covariance matrix calculation
G3S.cov.cc.corr_mat = ones(n_stocks)*G3S.cov.hist.rho_mean + eye(n_stocks)*(1-G3S.cov.hist.rho_mean); % "cc" stands for constant-correlation
G3S.cov.cc.cov_mat = corr2cov(G3S.cov.hist.sigma, G3S.cov.cc.corr_mat); 

% Shrinkage-towards-constant-correlation covariance matrix calculation
G3S.cov.k = 0.35;
G3S.cov.scc.cov_mat = G3S.cov.cc.cov_mat*G3S.cov.k + G3S.cov.hist.cov_mat*(1-G3S.cov.k); % "scc" stands for shrinkage towards constant correlation

% Heatmap of correlation matrix
figure;
h = heatmap(G3S.tickers, G3S.tickers, G3S.cov.hist.corr_mat);
h.Title = 'Correlation Matrix';
h.CellLabelFormat = '%.3f';
h.ColorLimits = [min(G3S.cov.hist.corr_mat(:)) 1];
colormap(flipud(gray));

% Heatmap of covariance matrices
minV = min([G3S.cov.hist.cov_mat(:); G3S.cov.scc.cov_mat(:)]);
maxV = max([G3S.cov.hist.cov_mat(:); G3S.cov.scc.cov_mat(:)]);

figure;

subplot(1,2,1);
h = heatmap(G3S.tickers, G3S.tickers, G3S.cov.hist.cov_mat);
h.Title = 'Covariance Matrix';
h.ColorLimits = [minV maxV];
h.CellLabelFormat = '%.3f';

subplot(1,2,2);
h = heatmap(G3S.tickers, G3S.tickers, G3S.cov.scc.cov_mat);
h.Title = 'Shrinkage Covariance Matrix';
h.ColorLimits = [minV maxV];
h.CellLabelFormat = '%.3f';


% Exponential mean calculation
G3S.mean.lambda = 0.001;
G3S.mean.exp_vec = zeros(n_days,1);
for i = 1:n_days
    G3S.mean.exp_vec(i,1) = exp(-G3S.mean.lambda*(n_days-i));
end
G3S.mean.exp_sum = sum(G3S.mean.exp_vec);
G3S.mean.mean_vec = zeros(n_stocks,1);
for i = 1:n_stocks
    G3S.mean.mean_vec(i,1) = (sum(G3S.returns(:,i).*G3S.mean.exp_vec)) * (252/ G3S.mean.exp_sum); % Annualized 
end

% Arithmetic mean calculation for comparison
G3S.mean.arit_mean_vec = zeros(n_stocks,1);
for i = 1:n_stocks
    G3S.mean.arit_mean_vec(i,1) =  mean(G3S.returns(:,i))*252;
end


%% 3) Portfolio frontier 

% Parameters calculation
G3S.EF.r_f = 0.03; % "EF" stands for efficient frontier
G3S.EF.ones = ones(n_stocks,1);
G3S.EF.A= G3S.EF.ones'*(G3S.cov.scc.cov_mat\G3S.mean.mean_vec);
G3S.EF.B= G3S.mean.mean_vec'*(G3S.cov.scc.cov_mat\G3S.mean.mean_vec);
G3S.EF.C= G3S.EF.ones'*(G3S.cov.scc.cov_mat\G3S.EF.ones);
G3S.EF.D = G3S.EF.B*G3S.EF.C - (G3S.EF.A)^2;
G3S.EF.K = G3S.EF.B - 2*G3S.EF.A*G3S.EF.r_f + G3S.EF.C*G3S.EF.r_f^2;

% Efficient frontier to plot with risk-free asset
G3S.EF.rf.mean = linspace(G3S.EF.r_f, max(G3S.mean.mean_vec)*3, 100); % "rf" stands for risk-free
m_rf = G3S.EF.rf.mean;
G3S.EF.rf.var = @(m_rf) (m_rf-G3S.EF.r_f).^2 / G3S.EF.K;

% Risky-only efficient frontier to plot
G3S.EF.ro.mean= linspace(G3S.EF.A/G3S.EF.C, max(G3S.mean.mean_vec)*3, 100); % "ro" stands for risky-only
m_ro = G3S.EF.ro.mean;
G3S.EF.ro.var = @(m_ro) (G3S.EF.C/G3S.EF.D)*(m_ro-G3S.EF.A/G3S.EF.C).^2 + 1/G3S.EF.C;

% Tangent portfolio calculation
G3S.EF.tang.weights = G3S.cov.scc.cov_mat\(G3S.mean.mean_vec - G3S.EF.ones*G3S.EF.r_f)*(1/(G3S.EF.A - G3S.EF.r_f*G3S.EF.C));
G3S.EF.tang.mean = G3S.EF.tang.weights' * G3S.mean.mean_vec;
G3S.EF.tang.sigma = sqrt(G3S.EF.tang.weights' * (G3S.cov.scc.cov_mat * G3S.EF.tang.weights));
G3S.EF.tang.Sharpe = (G3S.EF.tang.mean - G3S.EF.r_f)/G3S.EF.tang.sigma;


%% 4) Portfolio frontiers with constraints 

% Equality condition
Aeq = [(G3S.mean.mean_vec-G3S.EF.ones*G3S.EF.r_f)'; 1,0,1,0,0,0];
x0 = ones(n_stocks,1)*(1/6); % Equally weighted taken as starting point for numeric minimizations
G3S.EF.constr.eq.var = zeros(1,length(m_rf));
for i =1:length(m_rf)
    beq = [m_rf(1,i)-G3S.EF.r_f; 0.4];
    x = fmincon(@(x) x'*(G3S.cov.scc.cov_mat*x),x0,[],[],Aeq,beq);
    G3S.EF.constr.eq.var(1,i) = x'*(G3S.cov.scc.cov_mat*x);
end

% Inequality condition
Aeq = [(G3S.mean.mean_vec-G3S.EF.ones*G3S.EF.r_f)'];
A = eye(n_stocks)*(-1);
b = G3S.EF.ones*(-0.05);
G3S.EF.constr.ineq.var = zeros(1,length(m_rf));
for i =1:length(m_rf)
    beq = [m_rf(1,i)-G3S.EF.r_f];
    x = fmincon(@(x) x'*(G3S.cov.scc.cov_mat*x),x0,A,b,Aeq,beq);
    G3S.EF.constr.ineq.var(1,i) = x'*(G3S.cov.scc.cov_mat*x);
end

% Creation of new frontier with only the efficient part
min_var = min(G3S.EF.constr.ineq.var);
id_min = find(G3S.EF.constr.ineq.var == min_var);
m_eff = m_rf(1, id_min:length(m_rf));
G3S.EF.constr.ineq.mean_eff = m_eff;
tmp = G3S.EF.constr.ineq.var(1, id_min:length(m_rf));
G3S.EF.constr.ineq.var_eff = tmp;

%% Plot of results from (3) and (4)
figure
hold on
plot(sqrt(G3S.EF.rf.var(m_rf)), m_rf, 'Color', 'r');
plot(sqrt(G3S.EF.ro.var(m_ro)), m_ro, 'Color', 'b');
plot(0,G3S.EF.r_f, 'o', 'MarkerFaceColor','r', 'MarkerEdgeColor','k');
plot(sqrt(1/G3S.EF.C), G3S.EF.A/G3S.EF.C, 'o', 'MarkerFaceColor','b', 'MarkerEdgeColor','k');
plot(G3S.EF.tang.sigma, G3S.EF.tang.mean, 'o', 'MarkerFaceColor','g', 'MarkerEdgeColor','k');
title('Plot delle frontiere efficienti')
xlabel('Volatilità del portafoglio')
ylabel('Rendimento atteso del portafoglio')
legend("Frontiera con titolo risk-free", "Frontiera con solo titoli rischiosi","Titolo risk-free", "Portafoglio a minima volatilità", "Portafoglio tangente")
grid on
hold off

figure
hold on
plot(sqrt(G3S.EF.rf.var(m_rf)), m_rf, 'Color', 'r');
plot(G3S.EF.constr.eq.var.^(1/2), m_rf, 'Color', 'c');
plot(G3S.EF.constr.ineq.var_eff.^(1/2), m_eff, 'Color', 'k');
title('Plot delle frontiere efficienti (compresi quelli con vincoli aggiuntivi)')
xlabel('Volatilità del portafoglio')
ylabel('Rendimento atteso del portafoglio')
legend("Frontiera con titolo risk-free", "Frontiera con constraint di uguaglianza aggiuntivo", "Frontiera con constraint di disuguaglianza aggiuntivo")
grid on
hold off


%% 5) CAPM

% Loading of data and type conversion
SP500_file = readtable("SPX.csv");
SP500_file.Date = datetime(SP500_file.Date, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss''Z''');

% Elimination of duplicates
[~, idx] = unique(SP500_file.Date, 'stable');
SP500_clean = SP500_file(idx, :);

% Elimination of dates that do not appear in the stock returns table
date_SP500 = SP500_clean.Date;
date_Returns = Returns_date_matrix_clean.Date;
date_only_in_SP500 = setdiff(date_SP500, date_Returns);
SP500_clean = SP500_clean(~ismember(SP500_clean.Date, date_only_in_SP500), :);

% S&P500 returns calculation
Returns_date_SP500 = table('Size', [0 2], 'VariableTypes', {'datetime', 'double'}, 'VariableNames', {'Date', 'Return'});
for i = 1:length(SP500_clean{:,"Date"})-1
    Returns_date_SP500{i,"Return"} = log(SP500_clean{i+1,"PriceClose"} / SP500_clean{i,"PriceClose"});
    Returns_date_SP500{i,"Date"} = SP500_clean{i+1,"Date"};
end

% CAPM estimation
G3S.CAPM.SP500_ret = Returns_date_SP500{:,"Return"};
G3S.CAPM.stock_ret = G3S.returns;
G3S.CAPM.stock_ret = G3S.CAPM.stock_ret(2:length(G3S.CAPM.stock_ret),:);
G3S.CAPM.rf = ones(n_days-1, 1)*(0.02/252); % Annualized value is not suitable
G3S.CAPM.alpha = zeros(n_stocks,1);
G3S.CAPM.SE_alpha = zeros(n_stocks,1);
G3S.CAPM.beta = zeros(n_stocks,1);
G3S.CAPM.SE_beta = zeros(n_stocks,1);
% Complete storage of fit results
G3S.CAPM.stats = cell(n_stocks,1);
for i = 1:n_stocks
    G3S.CAPM.stats{i,1} = fitlm(G3S.CAPM.SP500_ret-G3S.CAPM.rf, G3S.CAPM.stock_ret(:,i)-G3S.CAPM.rf, "linear");
    G3S.CAPM.alpha(i,1) = G3S.CAPM.stats{i,1}.Coefficients{1,"Estimate"}*252;
    G3S.CAPM.SE_alpha(i,1) = G3S.CAPM.stats{i,1}.Coefficients{1,"SE"}*252;
    G3S.CAPM.beta(i,1) = G3S.CAPM.stats{i,1}.Coefficients{2,"Estimate"};
    G3S.CAPM.SE_beta(i,1) = G3S.CAPM.stats{i,1}.Coefficients{2,"SE"};
end

% Scatterplots for different stocks
for i=1:n_stocks
    figure
    plot(Returns_date_SP500{:,"Return"}-G3S.CAPM.rf, G3S.CAPM.stock_ret(:,i)-G3S.CAPM.rf, "o")
    grid on
    xlabel("S&P500 extra return")
    string = strcat(G3S.tickers(i), " extra return");
    ylabel(string)
    string= strcat("Scatterplot of ", G3S.tickers(i), " extra return against S&P500 extra return");
    title(string)
end
  

%% 6) Black-Litterman 

Capitalization = readtable("CompnayMarketCap.csv");

% Elimination of duplicates 
Capitalization.Date = datetime(Capitalization.Date, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss''Z''');
[~, idx_first] = unique(Capitalization.Date, 'stable');
Capitalization_clean = Capitalization(idx_first, :);

% Stocks values 
G3S.BL.cap = zeros(n_stocks,1); 
for i = 1:n_stocks
    G3S.BL.cap(i,1) = Capitalization_clean{end,G3S.tickers(1,i)}; % Most recent value is selected
end

% Capitalization weights 
G3S.BL.weights = zeros(n_stocks,1);
for i = 1:n_stocks
    G3S.BL.weights(i,1) = G3S.BL.cap(i,1)/sum(G3S.BL.cap);
end

% PI calculation 
% Tau is obtained using the tangent portfolio mean return from (3)
G3S.BL.tau = G3S.EF.A - G3S.CAPM.rf(1)*252*G3S.EF.C; % rf used in CAPM section is considered 
G3S.BL.PI_ann = G3S.BL.tau * G3S.cov.scc.cov_mat * G3S.BL.weights; % Annual
G3S.BL.PI_mon = G3S.BL.PI_ann / 12; % Monthly 


%% 7) Black-Litterman views

% In order to include month-to-month views we use monthly implicit returns
G3S.BL.n_views = 2; % 2 views selected

% View 1 
G3S.BL.view_1.cer = 0.4;

% View 2 calculation (combination of fit lines)
G3S.BL.view_2.beta_14 = (G3S.CAPM.beta(1) + G3S.CAPM.beta(4));
G3S.BL.view_2.beta_14_err = sqrt(G3S.CAPM.SE_beta(1)^2 + G3S.CAPM.SE_beta(4)^2);
G3S.BL.view_2.beta_26 = (G3S.CAPM.beta(2) + G3S.CAPM.beta(6));
G3S.BL.view_2.beta_26_err = sqrt(G3S.CAPM.SE_beta(2)^2 + G3S.CAPM.SE_beta(6)^2);
G3S.BL.view_2.z = (G3S.BL.view_2.beta_26 - G3S.BL.view_2.beta_14)/(sqrt(G3S.BL.view_2.beta_14_err^2 + G3S.BL.view_2.beta_26_err^2)); % Z-test variable
G3S.BL.view_2.p = 2*normcdf(-abs(G3S.BL.view_2.z)); % p-value (our certainty indicator)

% Views implementation 
G3S.BL.P = [0, 0, 0, 1, 0, 0; 1, -1, 0, 1, 0, -1];
G3S.BL.Q = [G3S.CAPM.alpha(4)/12; (G3S.CAPM.alpha(1) + G3S.CAPM.alpha(4) - G3S.CAPM.alpha(2) - G3S.CAPM.alpha(6))/12];
G3S.BL.cer_vec = [(1 - G3S.BL.view_1.cer)/G3S.BL.view_1.cer; (1 - G3S.BL.view_2.p)/G3S.BL.view_2.p]; % Certainty vector
G3S.BL.Omega = diag(diag(G3S.BL.P*G3S.cov.scc.cov_mat*G3S.BL.P')).*diag(G3S.BL.cer_vec); % Only diagonal terms since views errors are considered independent
S = size(G3S.cov.scc.cov_mat);
G3S.BL.PI_mon_post = ((G3S.BL.tau*G3S.cov.scc.cov_mat)\eye(S) + G3S.BL.P'*(G3S.BL.Omega\G3S.BL.P))\((G3S.BL.tau*G3S.cov.scc.cov_mat)\G3S.BL.PI_mon+G3S.BL.P'*(G3S.BL.Omega\G3S.BL.Q));
G3S.BL.PI_ann_post = G3S.BL.PI_mon_post*12; % Annualized 
G3S.BL.cov_mat_post = ((G3S.BL.tau*G3S.cov.scc.cov_mat)\eye(S) + G3S.BL.P'*(G3S.BL.Omega\G3S.BL.P))\eye(S);
G3S.BL.cov_mat_post_corr = G3S.BL.cov_mat_post+G3S.cov.scc.cov_mat; % Corrected posterior covariance matrix
G3S.BL.weights_post = (G3S.BL.cov_mat_post_corr\G3S.BL.PI_ann_post)./((G3S.BL.PI_ann_post)'*(G3S.BL.cov_mat_post_corr\ones(6,1))); % Tangent portfolio weigths post-views

% Heatmap of covariance matrix post-view
figure;
h = heatmap(G3S.tickers, G3S.tickers, G3S.BL.cov_mat_post_corr);
h.Title = 'Posterior Covariance Matrix';
h.CellLabelFormat = '%.3f';
h.ColorLimits = [min(G3S.BL.cov_mat_post_corr(:)) 1];
colormap(flipud(gray)); 


%% 8 TEV

% Benchmark Portfolio for TEV is the market portfolio found with BL
G3S.TEV.w_bench = G3S.BL.weights_post;
G3S.TEV.mupost = G3S.BL.PI_ann_post + 0.02*G3S.EF.ones; 

% Frontier coefficients
G3S.TEV.A_tev = G3S.EF.ones'*(G3S.BL.cov_mat_post_corr\G3S.TEV.mupost);
G3S.TEV.B_tev = G3S.TEV.mupost'*(G3S.BL.cov_mat_post_corr\G3S.TEV.mupost);
G3S.TEV.C_tev = G3S.EF.ones'*(G3S.BL.cov_mat_post_corr\G3S.EF.ones);
G3S.TEV.D_tev = G3S.TEV.B_tev * G3S.TEV.C_tev - (G3S.TEV.A_tev)^2; 
G3S.TEV.lambda1= G3S.TEV.A_tev / G3S.TEV.D_tev;
G3S.TEV.lambda2= (-G3S.TEV.C_tev) / G3S.TEV.D_tev;

% New optimal weights 
G3S.TEV.G = 0.01; % Arbitrary G value
G3S.TEV.weights = G3S.TEV.w_bench - G3S.BL.cov_mat_post_corr\(G3S.TEV.lambda1*G3S.EF.ones + G3S.TEV.lambda2*G3S.TEV.mupost)*G3S.TEV.G;
X = G3S.TEV.weights'*G3S.TEV.mupost;
G3S.TEV.var = G3S.TEV.weights' * (G3S.BL.cov_mat_post_corr)*G3S.TEV.weights;
G3S.TEV.var_eff = (G3S.TEV.C_tev/G3S.TEV.C_tev)*(X-(G3S.TEV.A_tev/G3S.TEV.C_tev))^2 + 1/G3S.TEV.C_tev;

% Check of consistency (smaller variance for equal expected return)
G3S.TEV.check = G3S.TEV.var_eff<G3S.TEV.var;