function aufgabe_4
   
    clc; close all;
    disp(' Starte Doppelstern-Simulation');
    
    doppelstern(1, 5, -1, 1, 1, 0.01);
end

function doppelstern(m1, m2, x1, x2, p, h)
    t_end = 20; 
    t = 0:h:t_end;
    N = length(t);
    
    y = zeros(8, 1);
    y(1:2) = [x1; 0];          
    y(3:4) = [x2; 0];         
    y(5:6) = [0; p/m1];        
    y(7:8) = [0; -p/m2];      
    
    f_ode = @(y) doppelstern_rhs(y, m1, m2);
    
    figure('Color', 'w', 'Position', [200, 200, 700, 600]);
    hold on; box on; grid on;
    axis equal;
    
    margin = max(abs([x1, x2])) * 2;
    xlim([-margin, margin]);
    ylim([-margin, margin]);
    xlabel('x-Position'); ylabel('y-Position');
    title('Doppelstern-Simulation (Klassisches Runge-Kutta-Verfahren)');
    
    h_mass1 = plot(y(1), y(2), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 8, 'DisplayName', 'Masse 1');
    h_mass2 = plot(y(3), y(4), 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 12, 'DisplayName', 'Masse 2');
    h_trace1 = animatedline('Color', 'r', 'LineStyle', ':', 'LineWidth', 1);
    h_trace2 = animatedline('Color', 'b', 'LineStyle', ':', 'LineWidth', 1);
    legend('Location', 'best');

    for k = 1:N
      
        x1_curr = y(1); y1_curr = y(2);
        x2_curr = y(3); y2_curr = y(4);
      
        set(h_mass1, 'XData', x1_curr, 'YData', y1_curr);
        set(h_mass2, 'XData', x2_curr, 'YData', y2_curr);
        addpoints(h_trace1, x1_curr, y1_curr);
        addpoints(h_trace2, x2_curr, y2_curr);
        
        drawnow;
        
        if k < N
            y = ruku_schritt(f_ode, y, h);
        end
    end
    disp('Simulation erfolgreich beendet.');
end

function y_neu = ruku_schritt(f, y, h)
    k1 = f(y);
    k2 = f(y + (h/2) * k1);
    k3 = f(y + (h/2) * k2);
    k4 = f(y + h * k3);
    
    y_neu = y + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
end

function dy = doppelstern_rhs(y, m1, m2)
    gamma = 1; 
    
    x1 = y(1:2);
    x2 = y(3:4);
    v1 = y(5:6);
    v2 = y(7:8);
    
    r_vektor = x2 - x1;
    r_norm = norm(r_vektor, 2);
    
    if r_norm < 1e-5
        F1 = [0; 0]; 
    else
        F1 = (gamma * m1 * m2 / (r_norm^3)) * r_vektor;
    end
    F2 = -F1;
    
    dy = zeros(8, 1);
    dy(1:2) = v1;        
    dy(3:4) = v2;        
    dy(5:6) = F1 / m1;   
    dy(7:8) = F2 / m2;  
end