function Aufgabe_1abc
   
    L_test = [1 0 0; -2 1 0; 4 5 1];
    R_test = [2 -1 6; 0 3 9; 0 0 -2];
    b_test = [18; -3; 231];
    
    x = vorrueck(L_test, R_test, b_test);
    disp('Lösung von Teil (a):');
    disp(x);
    
    A = L_test * R_test;  
    [L_calculated, R_calculated] = lr(A);
    disp('Berechnete untere Dreiecksmatrix L:');
    disp(L_calculated);
    disp('Berechnete obere Dreiecksmatrix R:');
    disp(R_calculated);

    plot_signals(); 
end