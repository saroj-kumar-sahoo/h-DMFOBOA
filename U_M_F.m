function [fit] = U_M_F(x, problem, opt_f)
%benchmark functions
D = length(x);

switch problem
  %%%%%%%%%%%%%%------ Unimodal function-------%%%%%%%%%%
   
    case 1  %Beale
            

        % output function value
        fit = (1.5 - x(1) + x(1).*x(2)).^2 + (2.25 - x(1) + x(1).*x(2).^2).^2 + (2.625 - x(1) + x(1).*x(2).^3).^2;
    

    case 2 %Bohachevsky2
        x1 = x(1);
x2 = x(2);

term1 = x1^2;
term2 = 2*x2^2;
term3 = -0.3 * cos(3*pi*x1) * cos(4*pi*x2);

fit = term1 + term2 + term3 + 0.3;


   
      case 3 %levy
        
        d = length(x);

for i = 1:d
	w(i) = 1 + (x(i) - 1)/4;
end

term1 = (sin(pi*w(1)))^2;
term3 = (w(d)-1)^2 * (1+(sin(2*pi*w(d)))^2);

sum1 = 0;
for i = 1:(d-1)
	wi = w(i);
        new = (wi-1)^2 * (1+10*(sin(pi*wi+1))^2);
	sum1 = sum1 + new;
end

fit = term1 + sum1 + term3;



    case 4 %Michalewiz
        sum1=0;
        for i=1:D
         y = sum1- sum((sin(x(i))*(sin(i*x(i).^2)/pi))^20);
        end
        fit = y;
  
    case 5 %Alpine
        sum1=0;
        for i=1:D
         y = sum1+sum( abs(x(i)*sin(x(i))+0.1*x(i)));
        end
        fit = y;
   
end
function o=Ufun(x,a,k,m)
o=k.*((x-a).^m).*(x>a)+k.*((-x-a).^m).*(x<(-a));
   