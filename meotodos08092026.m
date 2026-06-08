function laboratorio_integracion()
    clear; clc;
    fprintf('====================================================\n');
    fprintf('        SCRIPT DE INTEGRACIÓN NUMÉRICA              \n');
    fprintf('====================================================\n\n');

    %% 1. INGRESO DE DATOS DESDE PANTALLA
    % Ejemplos de entrada en consola:
    % Integral 1: @(x) 1/sqrt(2*pi)*exp(-x.^2/2)  | a = 0, b = 3
    % Integral 2: @(x) cos(x.^2)                  | a = 0, b = 2
    % Integral 3: @(x) x.^5 - 2*x.^3 + 4          | a = -2, b = 3
    
    % CORRECCIÓN AQUÍ: Se cambió 'r' por 's' para que acepte cadenas de texto correctamente
    func_str = input('Ingrese la función f(x) (ej: @(x) x.^5 - 2*x.^3 + 4): ', 's');
    f = str2func(func_str);
    
    a = input('Ingrese el límite inferior de integración (a): ');
    b = input('Ingrese el límite superior de integración (b): ');
    
    N = 12; % Subintervalos prefijados para los métodos compuestos

    %% 2. DETERMINACIÓN DEL NÓDULO N ÓPTIMO DE GAUSS-LEGENDRE
    syms x_sym;
    try
        f_sym = f(x_sym);
        [coefs, t] = coeffs(f_sym, x_sym);
        is_poly = true;
        grado = max(degree(f_sym, x_sym));
        
        % Una cuadratura de Gauss-Legendre con 'n' nodos es exacta 
        % para polinomios de grado <= 2n - 1.
        % Por tanto: n >= (grado + 1) / 2
        n_gauss = ceil((grado + 1) / 2);
        fprintf('\n[Info] Se detectó una función polinómica de grado %d.\n', grado);
        fprintf('[Info] El n óptimo de Gauss-Legendre para solución exacta es: %d\n\n', n_gauss);
    catch
        is_poly = false;
        n_gauss = 5; % Nodos por defecto para funciones no polinómicas
        fprintf('\n[Info] La función no es polinómica o no se pudo determinar su grado.\n');
        fprintf('[Info] Se usarán n = %d nodos óptimos para Gauss-Legendre.\n\n', n_gauss);
    end

    %% 3. CÁLCULO DE VALOR REAL (Para evaluar el Error Absoluto)
    try
        valor_real = double(int(f(x_sym), x_sym, a, b));
    catch
        valor_real = integral(f, a, b, 'AbsTol', 1e-15, 'RelTol', 1e-15);
    end

    %% 4. EJECUCIÓN DE LOS MÉTODOS NUMÉRICOS
    
    % A) Trapecio Compuesto
    [I_trap, pts_trap] = trapecio_compuesto(f, a, b, N);
    err_trap = abs(valor_real - I_trap);
    
    % B) Simpson 1/3 Compuesto
    [I_simp13, pts_simp13] = simpson13_compuesto(f, a, b, N);
    err_simp13 = abs(valor_real - I_simp13);
    
    % C) Simpson 3/8 Compuesto
    [I_simp38, pts_simp38] = simpson38_compuesto(f, a, b, N);
    err_simp38 = abs(valor_real - I_simp38);
    
    % D) Cuadratura de Gauss-Legendre
    [I_gauss, pts_gauss] = gauss_legendre(f, a, b, n_gauss);
    err_gauss = abs(valor_real - I_gauss);

    %% 5. IMPRESIÓN DE LA TABLA DE RESULTADOS
    fprintf('---------------------------------------------------------------------------------\n');
    fprintf('%-25s | %-12s | %-18s | %-15s\n', 'Método', 'Puntos F(x)', 'Aproximación', 'Error Absoluto');
    fprintf('---------------------------------------------------------------------------------\n');
    fprintf('%-25s | %-12d | %-18.10f | %-15.4e\n', 'Trapecio Compuesto', pts_trap, I_trap, err_trap);
    fprintf('%-25s | %-12d | %-18.10f | %-15.4e\n', 'Simpson 1/3 Compuesto', pts_simp13, I_simp13, err_simp13);
    fprintf('%-25s | %-12d | %-18.10f | %-15.4e\n', 'Simpson 3/8 Compuesto', pts_simp38, I_simp38, err_simp38);
    fprintf('%-25s | %-12d | %-18.10f | %-15.4e\n', 'Gauss-Legendre', pts_gauss, I_gauss, err_gauss);
    fprintf('---------------------------------------------------------------------------------\n');
    fprintf('Valor de referencia (Analítico/Integral): %.10f\n\n', valor_real);
end

%% =========================================================================
%% SUB-FUNCIONES DE LOS MÉTODOS NUMÉRICOS
%% =========================================================================

function [I, num_puntos] = trapecio_compuesto(f, a, b, N)
    h = (b - a) / N;
    x = linspace(a, b, N + 1);
    y = f(x);
    I = (h / 2) * (y(1) + 2 * sum(y(2:end-1)) + y(end));
    num_puntos = length(x);
end

function [I, num_puntos] = simpson13_compuesto(f, a, b, N)
    if mod(N, 2) ~= 0
        N = N + 1; 
    end
    h = (b - a) / N;
    x = linspace(a, b, N + 1);
    y = f(x);
    
    suma_impares = sum(y(2:2:end-1));
    suma_pares = sum(y(3:2:end-1));
    
    I = (h / 3) * (y(1) + 4 * suma_impares + 2 * suma_pares + y(end));
    num_puntos = length(x);
end

function [I, num_puntos] = simpson38_compuesto(f, a, b, N)
    if mod(N, 3) ~= 0
        N = N + (3 - mod(N, 3));
    end
    h = (b - a) / N;
    x = linspace(a, b, N + 1);
    y = f(x);
    
    idx = 1:N;
    suma_no_mult3 = sum(y(idx(mod(idx, 3) ~= 0) + 1));
    suma_mult3 = sum(y(idx(mod(idx, 3) == 0 & idx < N) + 1));
    
    I = (3 * h / 8) * (y(1) + 3 * suma_no_mult3 + 2 * suma_mult3 + y(end));
    num_puntos = length(x);
end

function [I, num_puntos] = gauss_legendre(f, a, b, n)
    i = 1:(n-1);
    beta = i ./ sqrt(4 * i.^2 - 1);
    J = diag(beta, 1) + diag(beta, -1);
    
    [V, D] = eig(J);
    t = diag(D);            
    w = (2 * V(1, :).^2)';  
    
    x = ((b - a) / 2) * t + ((b + a) / 2);
    w_transformados = ((b - a) / 2) * w;
    
    I = sum(w_transformados .* f(x)');
    num_puntos = n;
end