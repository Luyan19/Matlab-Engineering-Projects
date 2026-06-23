function aufgabe_3
    clear; clc; close all;
    
    run_aufgabe_1();
    run_aufgabe_2();
end

function run_aufgabe_1()
    disp('=== Erste Aufgabe: Regula Falsi ===');
    f = @(x) 1 + cos(x).*cosh(x);
    
    x_plot = linspace(0, 5, 1000);
    figure('Color', 'w', 'Name', 'Regula Falsi - Funktion');
    plot(x_plot, f(x_plot), 'k-', 'LineWidth', 1.5); hold on;
    plot([0 5], [0 0], 'r--'); grid on; box on;
    xlabel('x'); ylabel('f(x)');
    title('Plot von f(x) = 1 + cos(x)cosh(x)');
    
    a = 1.5; b = 2.0; tol = 1e-10;
    nullstelle = regulafalsi(f, a, b, tol);
    fprintf('Die kleinste positive Nullstelle ist: %.11f\n\n', nullstelle);
end

function run_aufgabe_2()
    disp('=== Zweite Aufgabe: 2D-Newton-Verfahren ===');
    tol = 1e-8; max_iter = 100;
    
    disp('Aufruf 1: Startpunkt x0 = [0; -4]');
    [x_pos1, iter1] = newton_2d([0; -4], tol, max_iter);
    fprintf('Ergebnis: [%.4f; %.4f] nach %d Iterationen\n\n', x_pos1(1), x_pos1(2), iter1);
    
    disp('Aufruf 2: Startpunkt x0 = [0; 4]');
    [x_pos2, iter2] = newton_2d([0; 4], tol, max_iter);
    fprintf('Ergebnis: [%.4f; %.4f] nach %d Iterationen\n\n', x_pos2(1), x_pos2(2), iter2);
end

function c = regulafalsi(f, a, b, tol)
    c = b - (f(b) * (b - a)) / (f(b) - f(a));
    err = inf;
    while err > tol
        c_alt = c;
        if f(a) * f(c_alt) < 0
            b = c_alt;
        else
            a = c_alt;
        end
        c = b - (f(b) * (b - a)) / (f(b) - f(a));
        err = abs(c - c_alt);
    end
end

function [x, iter] = newton_2d(x0, tol, max_iter)
    x = x0; iter = 0; err = inf;
    while err > tol && iter < max_iter
        F = F_gesamt(x); J = J_gesamt(x);
        delta_x = J \ (-F);
        x = x + delta_x;
        err = norm(delta_x, 2);
        iter = iter + 1;
    end
end

function F = F_gesamt(x)
    a1 = [0; 0]; a2 = [1; 1]; s1 = 10; s2 = 10; l1 = 2; l2 = 2; G = [0; -1*9.81];
    F1 = s1 * (l1 / norm(x - a1, 2) - 1) * (x - a1);
    F2 = s2 * (l2 / norm(x - a2, 2) - 1) * (x - a2);
    F = F1 + F2 + G;
end

function J = J_gesamt(x)
    a1 = [0; 0]; a2 = [1; 1]; s1 = 10; s2 = 10; l1 = 2; l2 = 2; I = eye(2);
    v1 = x - a1; norm1 = norm(v1, 2);
    J1 = s1 * ((l1 / norm1 - 1) * I - l1 * (v1 * v1') / (norm1^3));
    v2 = x - a2; norm2 = norm(v2, 2);
    J2 = s2 * ((l2 / norm2 - 1) * I - l2 * (v2 * v2') / (norm2^3));
    J = J1 + J2;
end

%% ANTWORT ZU DER ZUSATZFRAGE (ERKLÄRUNG DER KONVERGENZ)
%
% Frage: Wie sind die unterschiedlichen Ergebnisse zu erklären?
%
% Antwort: 
% Das nichtlineare Feder-Masse-System besitzt aufgrund seiner physikalischen 
% Geometrie mehrere theoretische Gleichgewichtslagen (Nullstellen des Kraftvektors F).
%
% 1. Konvergenz bei x0 = [0; -4]: 
%    Dieser Startpunkt liegt im Einzugsbereich (Basin of Attraction) der physikalisch 
%    stabilen Gleichgewichtslage. Die Masse konvergiert in ein stabiles Minimum 
%    der potenziellen Energie unterhalb der Aufhängungspunkte.
%
% 2. Konvergenz bei x0 = [0; 4]: 
%    Dieser weit oben liegende Startpunkt steuert eine instabile bzw. rein mathematische 
%    Gleichgewichtslage oberhalb der Punkte an (inverser Zustand).
%
% Da das mehrdimensionale Newton-Verfahren ein numerisch *lokales* Umgebungsverfahren ist, 
% hängt der Konvergenzpunkt (Attraktor) fundamental von der Wahl des initialen Startwerts ab.