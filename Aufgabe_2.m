function aufgabe_2
    %% (a) Evaluierung schlecht konditionierter Matrizen (Hilbert-Matrix)
    n_values = 2:13;
    T = zeros(length(n_values),6);
    for i = 1:length(n_values)
        n = n_values(i);
        A = hilb(n);
        x_true = ones(n,1);
        b = A*x_true;
        
        T(i,1) = n;
        T(i,2) = cond(A,inf)*1e-16; 
        
        x_bs = A\b;
        T(i,3) = norm(x_true-x_bs, inf)/norm(x_true, inf);
        
        [L,U,P] = lu(A);
        y_lr = L\(P*b);
        x_lr = U\y_lr;
        T(i,4) = norm(x_true-x_lr, inf)/norm(x_true, inf);
        
        R = chol(A);
        y_chol = R'\b;
        x_chol = R\y_chol;
        T(i,5) = norm(x_true-x_chol, inf)/norm(x_true, inf);
        
        T(i,6) = norm(A*x_chol-b, inf);
    end
    disp('=== Tabelle T ===');
    disp(array2table(T, 'VariableNames', ...
        {'n', 'Konditionszahl_x1e16', 'Fehler_Backslash', ...
         'Fehler_LU', 'Fehler_Cholesky', 'Probe'}));

    %% (b) Tridiagonalmatrix-Löser (Cholesky-Verfahren)
    n_b = 3;  
    s = ones(n_b,1);  
    f = ones(n_b,1);
    a_diag = s; 
    a_diag(1:end-1,1) = a_diag(1:end-1,1) + s(2:end,1);
    b_sub = -1*s(1:end-1,1); 
    u = tridiagloes(a_diag, b_sub, f);  
    disp('=== Lösung für Teil (b) ===');
    disp('u =');
    disp(u);

    %% (c) Geometrische Transformation mittels SVD (Singulärwertzerlegung)
    ente = [0 1 1 1.5 2.5 3 3 4 2 2 1 -3.7 -5 -4 -3 0;
            1 0 3.5 4 4 3.5 3 3 2 -1 -2 -2 1 0 1 1];
    A_mat = [1.5 0.5; 0.5 1.5];
    t_param = linspace(0, 2*pi, 100);
    r_rad = 6;  
    kreis = [r_rad * cos(t_param); r_rad * sin(t_param)];
    
    [U_mat, S_mat, V_mat] = svd(A_mat);
    ente_VT = V_mat' * ente;         
    kreis_VT = V_mat' * kreis;     
    ente_SVT = S_mat * V_mat' * ente;     
    kreis_SVT = S_mat * V_mat' * kreis; 
    ente_A = A_mat * ente;           
    kreis_A = A_mat * kreis;        
    
    % Visualisierung der Transformationen
    figure('Color', 'w'); 
    subplot(2,2,1);
    plot(ente(1,:), ente(2,:), 'k', 'LineWidth', 1.5); hold on;
    plot(kreis(1,:), kreis(2,:), 'k', 'LineWidth', 1.5);
    title('Ausgangsbild');
    xticks(-10:5:10); yticks(-10:5:10);
    xlim([-10 10]); ylim([-10 10]);
    box on; axis equal; grid on;

    subplot(2,2,2);
    plot(ente_VT(1,:), ente_VT(2,:), 'k', 'LineWidth', 1.5); hold on;
    plot(kreis_VT(1,:), kreis_VT(2,:), 'k', 'LineWidth', 1.5);
    title('Nach orth. Trafo. V^T');
    xticks(-10:5:10); yticks(-10:5:10);
    xlim([-10 10]); ylim([-10 10]);
    box on; axis equal; grid on;

    subplot(2,2,3);
    plot(ente_SVT(1,:), ente_SVT(2,:), 'k', 'LineWidth', 1.5); hold on;
    plot(kreis_SVT(1,:), kreis_SVT(2,:), 'k', 'LineWidth', 1.5);
    title('Nach Streckung \Sigma');
    xticks(-10:5:10); yticks(-10:5:10);
    xlim([-10 10]); ylim([-10 10]);
    box on; axis equal; grid on;

    subplot(2,2,4);
    plot(ente_A(1,:), ente_A(2,:), 'k', 'LineWidth', 1.5); hold on;
    plot(kreis_A(1,:), kreis_A(2,:), 'k','LineWidth', 1.5);
    title('Nach orth. Trafo. U');
    xticks(-10:5:10); yticks(-10:5:10);
    xlim([-10 10]); ylim([-10 10]);
    box on; axis equal; grid on;
end

%% Subfunktion: Cholesky-Löser für Tridiagonalmatrizen
function u = tridiagloes(a,b,f)
    u = f; 
    n = height(a); 
    c = zeros(n,1); 
    d = zeros(n-1,1); 
    
    for i = 1:n
        if i==1
            c(i) = sqrt(a(i));
        else
            d(i-1) = b(i-1)/c(i-1);    
            c(i) = sqrt(a(i)-d(i-1)^2);
        end 
    end
    
    y = ones(n,1);
    for i = 1:n
        if i == 1
            y(i) = f(i)/c(i);
        else
            y(i) = (f(i)-d(i-1)*y(i-1))/c(i);
        end    
    end    
    
    for i = n:-1:1
        if i == n
            u(i) = y(i)/c(i);
        else
            u(i) = (y(i)-d(i)*u(i+1))/c(i);
        end
    end
end

%% ANTWORTEN ZU DEN THEORETISCHEN FRAGEN
% % Welcher Algorithmus schneidet am schlechtesten ab?
% Bei extrem schlecht konditionierten Matrizen (ab n=12) scheitern alle 
% drei direkten Verfahren (Backslash, LU und Cholesky) und liefern relative 
% Fehler weit über 100%. Die signifikanten Stellen gehen aufgrund der 
% extremen Konditionierung vollständig verloren.
%
% % Was geschieht, wenn man die Tabelle bis n = 14 oder n = 15 erstellen will?
% Die Konditionszahl wächst rasant und überschreitet bei n >= 14 die Grenze 
% der Maschinengenauigkeit (eps ≈ 2.22e-16). Das System wird numerisch singulär. 
% MATLAB bricht nicht ab, gibt jedoch eine explizite Warnung aus: 
% "Warning: Matrix is close to singular or badly scaled."