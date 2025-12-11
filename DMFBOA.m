clc;
clear all;
% tic;
format long;
format compact;
% 'DE/target-to-best/2/bin/'
%Xmin=-100;
%Xmax=100;
fprintf(1,'Problem id\t\t\tMedian\t\t\tMean\t\t\t\tStd\n');
problemSet = [1:5];
for problemIndex =1
    

    problem = problemSet(problemIndex);
 switch problem
         case 1   % Beale function
           
              LB = -4.5; UB = 4.5; D=2;
                   LL = LB*ones(1,D);
                   UL = UB*ones(1,D);
                   opt_f = 0;

 
	    case 2 %Bohachevsky
         		 LB = -100; UB = 100; D=2;
                   LL = LB*ones(1,D);
                   UL = UB*ones(1,D);
                   opt_f = 0;

  

    case 3   %levy          
                   LB = -10; UB = 10; D=2;
                   LL = LB*ones(1,D);
                   UL = UB*ones(1,D);
                   opt_f = 0;
    case 4 % mICHALEWIZ
                   LB = 0; UB = pi;D=10;
                   LL = LB*ones(1,D);
                   UL = UB*ones(1,D);
                   opt_f = -0.966015;
  
    case 5    %Alpine          
                   LB = -10; UB = 10; D=30;
                   LL = LB*ones(1,D);
                   UL = UB*ones(1,D);
                   opt_f = 0;

         
    end


       
    % Record the best results
   SR = 0;
    SR1=0;
    outcome = [];
 
    time = 1;
  
    % The total number of runs
    totalTime =30;
    error=1e-8;
    tot_time1 = zeros(1,totalTime);
    
    FE1=zeros(1,totalTime);
    % Main body which was developed by the authors
    I_NP = 30;%  Number of population members.
    I_D = D; % Number of parameters of the objective function.
    FVr_minbound = LL;
    FVr_maxbound = UL;
    Lbound = LL;
    Ubound = UL;
    MAX_FEs =D*10000;
     %MAX_FEs =250000;
    Total_I_iter=1000;
    %D*100
    NF=I_NP;
    sorting=zeros(I_NP,I_D+1);
    while time <= totalTime
        tic;
        %-----Initialize population and some arrays-------------------------------
 
        pop_3 = zeros(2*I_NP, I_D); %initialize FM_pop to gain speed
        tempval=zeros(I_NP,1);
        tempval1=zeros(I_NP,1);
        fitnesspop1=zeros(2*I_NP,1);
        FM_ui=zeros(I_NP,D);
        c=0.01;
        p=0.8;
        a=0.1;
        a1=(0.3-0.1)/Total_I_iter;
% a1=0.1;
% a2=0.3;
b=1;
Moth_pos=zeros(I_NP, I_D);
OP=zeros(I_NP, I_D);
        Moth_pos1=zeros(I_NP, I_D);
        FM_pop=zeros(I_NP, I_D);
        Seco = zeros(size(FM_pop));
        FM_popold = zeros(size(FM_pop)); % toggle population
        val = zeros(I_NP, 1);    %create and reset the "cost array"
        F=zeros(I_NP, 1);  %fragnance
        FVr_bestmem = zeros(1, I_D); % best population member ever
        sorted_population=zeros(I_NP, I_D);
        FVr_bestmemit = zeros(1, I_D); % best population member in iteration
          J=zeros(I_NP, I_D);
        I_nfeval = 0; 
     %FM_pop = repmat(FVr_minbound, I_NP, 1) + rand(I_NP, I_D).* (repmat(FVr_maxbound, I_NP, 1) - repmat(FVr_minbound, I_NP, 1));

      pop_1=repmat(FVr_minbound, I_NP, 1) + rand(I_NP, I_D).* (repmat(FVr_maxbound, I_NP, 1) - repmat(FVr_minbound, I_NP, 1));
      %ones(I_NP, 1)* LB(1,:)+rand(I_NP,I_D).*(ones(I_NP, 1)* (UB(1,:) - LB(1,:)));  % see Eq.1 in [1]
           OP=rand(I_NP, I_D).* (repmat(FVr_maxbound, I_NP, 1) - repmat(FVr_minbound, I_NP, 1))-pop_1;  %---{– – Opposition-based learning method – –}
           pop_2=pop_1+rand(I_NP,I_D).*(rand(I_NP,I_D).*OP-pop_1);  %--– dynamic-opposite learning (DOL) method – –}
           for i=1:2*I_NP
               pop_3(1:I_NP,:)=pop_1(1:I_NP,:);
               pop_3(I_NP+1:2*I_NP,:)=pop_2(1:I_NP,:);
           end
           for ip=1:2*I_NP
                 if pop_3(ip,:)<LL(1,:),  pop_3(ip,:)=LL(1,:)+rand()*(UL(1,:)-LL(1,:)); end,  
                 if pop_3(ip,:)>UL(1,:),  pop_3(ip,:)=UL(1,:)-rand()*(UL(1,:)-LL(1,:)); end, 
                  fitnesspop1(ip) = U_M_F( pop_3(ip,:),problem);  
                  FE1=FE1+1;
           end
             sorting1(:,1)= fitnesspop1(:,1);
    sorting1(:,2:(I_D+1))=pop_3;
     pop_in=sortrows(sorting1,1);
    FM_pop=pop_in(1:I_NP,2:(I_D+1));
     %------Evaluate the best member after initialization----------------------
 
        I_best_index = 1;     % start with first population member
        %val(1)= feval(fhd,(FM_pop(1, :))',problem);
       val(1)= U_M_F(FM_pop(I_best_index, :), problem);   %%%FL
        F_bestval = val(1);     % best objective function value so far
        I_nfeval = I_nfeval + 1;
        for k = 2 : I_NP       % check the remaining members
            %val(k) = feval(fhd,(FM_pop(k, :))',problem);
           val(k) = U_M_F(FM_pop(k, :), problem);
            I_nfeval = I_nfeval + 1;
            if (val(k) < F_bestval)
                I_best_index = k;    % save its location
                F_bestval = val(k);
            end
        end
        FVr_bestmem = FM_pop(I_best_index, :); % best member of current iteration
        I_iter = 1;
  % while (I_nfeval <= MAX_FEs)
       while (I_iter <= Total_I_iter)

            count = 0;
            FM_popold = FM_pop;
%              for k = 1 : I_NP       % check the remaining members
%              F(k) = c*(abs(tempval(k)))^a;%%%calculation of fragrance in BOA
%              end
            
% [AA ll]=min(val); B=FM_pop(ll,:);
 if (I_iter ==1)
    sorting(:,1)= val(:,1);
    sorting(:,2:(I_D+1))=FM_pop;
    C=sortrows(sorting,1);
    Flame=C(:, 2:(I_D+1));
 end
    
 a=-1+I_iter*((-1)/Total_I_iter);

%[BB tt]=min(val); B=FM_pop(tt,:);
 count = 0;
  
 %update moths

  for ss = 1 : I_NP
       
            if I_NP<=NF % Update the position of the moth with respect to its corresponsing flame
              
 %%%Staring of BOA algorithm means both exploration and exploitation phase  have added in exploration phase of MFO algorithm      
%[AA ll]=max(F); A=FM_pop(ll,:);
[BB tt]=min(tempval); B=FM_ui(tt,:);
F(ss) = c*(abs(tempval(ss)))^a;
 
      if rand<p
 %%%%%%%%%%%%%%%buterfly local and global phase%%%%%%%
                 
               Moth_pos(ss,:)= FM_pop(ss,:)+(((rand(1,I_D).^2).*(B(1,:))- FM_pop(ss,:))).*F(ss); %update with butterfly

              else
                  for Ss=1:I_NP
                 ind1 = ceil(rand(1,1)*I_NP);
                 ind2 = ceil(rand(1,1)*I_NP);
                 while (ind1==ind2 | ind1==Ss | ind2==Ss)
%                  while (ind1==ind2 | ind1==i) || (ind1==ind2 | ind2==i) 
                    ind1=ceil(I_NP*rand(1,1));
                    ind2=ceil(I_NP*rand(1,1));
                 end
                   end
                Moth_pos(ss,:)= FM_pop(ss,:)+((rand(1,I_D).^2).* FM_pop(ind1,:)- FM_pop(ind2,:)).*F(ss);   
  end
            end
           

            %Exploitation phase of MFO
            
            if I_NP>NF % Update the position of the moth with respct to one flame
                
                % Eq. (3.13)
                distance_to_flame=abs(sorted_population(ss,:)-Moth_pos(ss,:));
                b=1;
                t=(a-1)*rand+1;
                
                % Eq. (3.12)
                Moth_pos(ss,:)=distance_to_flame*exp(b.*t).*cos(t.*2*pi)+Flame(NF,:);
            end
  end     
          
  
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
           FM_ui=Moth_pos;
           for Si=1:I_NP
                for Sj=1:D
                if(FM_ui(Si, Sj) < Lbound(1,Sj))
                    FM_ui(Si, Sj) = FVr_minbound(1,Sj) + (FVr_maxbound(1,Sj)-FVr_minbound(1,Sj)) .* rand(1,1);
 
                end
                if(FM_ui(Si, Sj) > Ubound(1,Sj))
                    FM_ui(Si, Sj) = FVr_minbound(1,Sj) + (FVr_maxbound(1,Sj)-FVr_minbound(1,Sj)) .* rand(1,1);
                end
                end 
           end
                              for kk = 1 : I_NP
               %tempval(kk) = feval(fhd,(FM_ui(kk,:))',problem);
               tempval(kk) =U_M_F(FM_ui(kk, :),problem); 
               %U_M_F(FM_ui(kk, :), problem);
            end 
                    for Ii = 1 : I_NP                   
                     I_nfeval = I_nfeval + 1;
%                      if (I_nfeval >= MAX_FEs) % Too many FE
%                         break; 
                     end 
       %%%%% MODIFIED DOL JUMPING RATE I.E. if rand<0.5 apply SQI else
       %%% apply jumping equation
   if rand<0.5
        ind1 = ceil(rand(1,1)*I_NP);
                 ind2 = ceil(rand(1,1)*I_NP);
                 while (ind1==ind2 | ind1==i | ind2==i)
%                  while (ind1==ind2 | ind1==i) || (ind1==ind2 | ind2==i) 
                    ind1=ceil(I_NP*rand(1,1));
                    ind2=ceil(I_NP*rand(1,1));
                 end
                 a11 = FM_pop(ind1, :);
                 b11 = FM_pop(ind2, :);
                 fa=val(ind1);
                 fb=val(ind2);
                 A=fa.*(b11(1,:).^2 - FM_pop(ss,:).^2 ) + fb.*(FM_pop(ss,:).^2 - a11(1,:).^2 ) + val(ss).*( a11(1,:).^2 -b11(1,:).^2 );
                 B=fa.*(b11(1,:) - FM_pop(ss,:) ) + fb.*( FM_pop(ss,:) - a11(1,:) )+val(ss).*( a11(1,:) - b11(1,:) );
                 Seco(i,:)=(1/2).*(A./B);
                %Check for constraint violations
                   for jj=1:D
                 if Seco(i,jj)<LL(1,jj)  
                     Seco(i,jj)=LL(1,jj)+rand().*(UL(1,jj)-LL(1,jj)); 
                 elseif Seco(i,jj)>UL(1,jj)  
                     Seco(i,jj)=LL(1,jj)+rand().*(UL(1,jj)-LL(1,jj)); 
                 end
                 end
           % end  
%                    D in Eq. (3.13)
                 
                Moth_pos(ss,:)= Seco(i,:);
   else
          w=10; %   the weight value
           OPJ=ones(I_NP, 1)*(Ubound(1,:) + Lbound(1,:))-J;  %---{– – Opposition-based jumping method – –}
           pop_2= Moth_pos+(w*rand(I_NP,I_D)).*(rand(I_NP,I_D).*OPJ- Moth_pos);  %--– dynamic-opposite jumping (DOL) method – –}
            J1=[ Moth_pos;pop_2];
          
                 %%%%%%CONSTRAINT CHECK%%%%
                  for pk=1:I_D
                 if J1(i,pk)<LL(1,pk)
                    J1(i,pk)=LL(1,pk)+rand()*(UL(1,pk)-LL(1,pk));
                 end  
                 if J1(i,pk)>UL(1,pk)
                    J1(i,pk)=LL(1,pk)+rand()*(UL(1,pk)-LL(1,pk));
                 end  
                  end 
                 for Kk = 1 : I_NP
               %tempval(kk) = feval(fhd,(FM_ui(kk,:))',problem);
               tempval1(Kk) =U_M_F(J1(Kk, :),problem);   
               %feval(fhd,(J(kk, :))', problem);
            end 

                     for SK = 1 : I_NP 
                if (tempval1(SK) < val(SK))
                    FM_pop(SK, :) = J1(SK, :);
                    val(i) = tempval1(SK);          
                    if (tempval1(SK) < F_bestval)
                        F_bestval = tempval1(SK);
                        FVr_bestmem = J1(SK, :);
                        I_best_index = SK;
                    end
                else
                    count = count + 1;
                end
                end
   end  
                NF=round(NF-I_iter*((NF-1)/Total_I_iter));
            sorting(:,1)= tempval1(:,1);
    sorting(:,2:(I_D+1))=FM_pop;
    C=sortrows(sorting,1);
    Flame=C(:, 2:(I_D+1));
 
         ww(I_iter)= (F_bestval);
        gg(I_iter)=I_iter;
        I_iter = I_iter + 1;

       end
        if F_bestval <= error
               SR1 = SR1 + 1 ;
        end
            
        outcome = [outcome F_bestval];
        tot_time1(time) = toc;
        FE1(time) = I_nfeval;
         time = time + 1;
         
  F_bestval
    
    end
    gg;
    ww;
      min(outcome);
      FVr_bestmem;
%     pause;
%   
    plot(gg, ww,'-K ','linewidth',1)
            h = legend('hMFOBOA',2);
            set(h,'Interpreter','none')
           %axis([-10 30 -10 50])
            xlabel('Fitness Evaluation');
            ylabel('log(f(x)-f(x*))');
            title('Converges graph of function No 2' );
%           grid on;
            hold on;
            %outcome = [outcome F_bestval];
  
% --- Display the result
    fprintf(1,'Problem %d\t\t\t%0.2e\t\t\t%0.2e\t\t\t%0.2e\n',...
        problem,median(outcome),mean(outcome),std(outcome));
fprintf('-------------------------------------------------------------------------------\n'); 
 %%%

end
toc;