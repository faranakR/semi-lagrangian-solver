clc; close all; clear variables;

xmin = -2.25;
xmax =  2.25; 
x    = linspace(xmin, xmax, 100); 

a    = 2; 
f         = @(x, a) (x.^2 - a); 
f_wrapped = @(x)    (f(x, a)) ;

f_wrapped_newton = @(x) (f(x, a) - x); 
f_prime_newton   = @(x)    2*x - 1; 

g = @(x) x; 
y = f(x, a);

figure(1); 
plot(x, y, 'k--', LineWidth=2.5);
hold on;
plot(x, g(x), 'b-.', LineWidth=2.5)
xlim([x(1) x(end)])
ylim([min(min(y, g(x))) max(max(y, g(x)))])
grid on; 

%% Fixed-point interation
% p_n+1 = g(p_n)
% stop when p_n -> p
% p = lim p_n (n->inf) = lim g_p_n-1 (n->inf) = g(p)
p0 = -4:0.5:4;
fprintf("---- Results for Fixed-point ----\n")
for i = 1:length(p0)
    p_found = fixed_point_iter(f_wrapped, p0(i)); 
    fprintf("For initial guess : %.2f, P is: %.2f\n", p0(i), p_found)
end

fprintf("\n---- Results for Newton ----\n")
for i = 1:length(p0)
    p_found = newton_iter(f_wrapped_newton, f_prime_newton, p0(i)); 
    fprintf("For initial guess : %.2f, P is: %.2f\n", p0(i), p_found)
end

