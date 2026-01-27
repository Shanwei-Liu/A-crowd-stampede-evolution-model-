clc
clear
close all
%% SIMULATION PARAMETERS
% EVACUATION ENVIRONMENT
Lx=5;Ly=7;Ly2=1;
gap_safe=2.5;
SE=[0,-3];
%EVACUATION PEDESTRIAN
Num_p=80;
ri = 0.25.*ones(Num_p,1);
r_density=3*ri;
mi=60;
v_max=3; 
E = zeros(Num_p,1);       
rho_max = 9;               
tau = 2 * pi * rand(Num_p,1);   
g = 9.8;                        
Lk = 1.7 * ones(Num_p,1);      
Kk = zeros(Num_p,1);
Dk = zeros(Num_p,1);
fallen = zeros(Num_p, 1); 
last_fallen = zeros(Num_p, 1); 
aerfa=0.8;
fai=0.7;
derta=0.3; 
lamada = 0.7;                
beita=0.3; 
r0=5;
gama1=0.3;
gama2=0.3;
gama3=0.3;
dt_real = 18.08 / 2703;

%%  Kk & Dk
Kk = 3888.28 - 1498.92 .* Lk - 14.96 .* mi;
Dk = -2656.34 + 1491.28 .* Lk + 3.09 .* mi;
Ik = (1/3) * mi .* Lk.^2;       
load('initial_pedes_co.mat','initial_pedes_co')
kesai_special = 0.2;                     
kesai_vec = zeros(Num_p,1);              
num_special = max(1, round(0.05 * Num_p));  
special_ids = randperm(Num_p, num_special); 
kesai_vec(special_ids) = kesai_special;     

%% PARAMETERS IN GOVERNING EQUATION 
t_i=0.5;
Ai=2000;
Bi=0.08;
k=1.2E5;
kappa=2.4E5;

%% INITIALIZATION
Vel=zeros(Num_p,2);
Mar=zeros(Num_p,1);
Loc=initial_pedes_co(:,2:3);
global Ntotal last_contact_time
if isempty(Ntotal)
    Ntotal = zeros(Num_p,1);
    last_contact_time = zeros(Num_p,1);
end

%%% PERSONALITY ASSIGNMENT AND COLOR SETTING
Record=[zeros(Num_p,1), (1:Num_p)', zeros(Num_p,1), Loc]; % Time,id,v,x,y

%% 
num_SP = 20;
num_FB = 20;
num_MP = 20;
num_JW = 20;

%% 
% SP: x_i ∈ [0.8,1]
x_SP = 0.8 + (1-0.8)*rand(num_SP,1);

% MP: x_i ∈ [0.6,0.8)
x_MP = 0.6 + (0.8-0.6)*rand(num_MP,1);

% JW: x_i ∈ [0.1,0.6)
x_JW = 0.1 + (0.6-0.1)*rand(num_JW,1);

% FB: x_i ∈ [0,0.1)
x_FB = 0 + 0.1*rand(num_FB,1);

%%
x_i = [x_SP; x_MP; x_JW; x_FB];
perm = randperm(Num_p);
x_i = x_i(perm);

%% 
state_type = strings(Num_p,1);
for i = 1:Num_p
    if x_i(i) >= 0.8
        state_type(i) = "SP";
    elseif x_i(i) >= 0.6
        state_type(i) = "MP";
    elseif x_i(i) >= 0.1
        state_type(i) = "JW";
    else
        state_type(i) = "FB";
    end
end

%%
s_t = zeros(Num_p, 1);
s_t(state_type=="SP" | state_type=="MP") = 1;

%% 
colors = zeros(Num_p,3);
colors(state_type=="SP", :) = repmat([0.8000 0 0], sum(state_type=="SP"), 1);  
colors(state_type=="MP", :) = repmat([0.1843 0.3333 0.5922], sum(state_type=="MP"), 1);  
colors(state_type=="JW", :) = repmat([0.8000 0.6000 0.0000], sum(state_type=="JW"), 1); 
colors(state_type=="FB", :) = repmat([0.3294 0.5098 0.2078], sum(state_type=="FB"), 1);  

%% 
ORD = false(Num_p,1);   
ORD([56,64]) = true;       
ri(ORD) = ri(ORD) * 1;   

%% SIMULATION STARTS
TimeStep=20000;
dt=0.001;
Loc_history = zeros(TimeStep, Num_p, 2);  
Mar_history = zeros(TimeStep, Num_p);       
color_history = zeros(TimeStep, Num_p, 3);

%% 
state_log = {};                    
last_state = state_type;            
for i = 1:Num_p
    switch state_type(i)
        case "SP",  color0 = [0.8000 0 0];
        case "MP",  color0 = [0.1843 0.3333 0.5922];
        case "JW",  color0 = [0.8000 0.6000 0.0000];
        case "FB",  color0 = [0.3294 0.5098 0.2078];
    end
    state_log{end+1,1} = 0;           
    state_log{end,2}   = i';  
    state_log{end,3}   = char(state_type(i));  
    state_log{end,4}   = char(state_type(i));  
    state_log{end,5}   = color0;      
end

% 
omega = zeros(Num_p,1); 
theta = zeros(Num_p,1); 
omega_history = zeros(TimeStep, Num_p);
tau_history = zeros(TimeStep, Num_p);   
F4_total_history = zeros(TimeStep,1);
fallen_history = zeros(TimeStep, Num_p);
stop_simulation = false;
%% 
Loc0 = squeeze(Loc_history(1,:,:));
color0 = squeeze(color_history(1,:,:));
[ped_handles, text_handles, hLegend] = init_plot(Num_p, Loc, state_type, ri, Lx, Ly, Ly2, gap_safe, colors, ORD);
drawnow;

steps = 0;

while ~stop_simulation && steps < TimeStep
    steps = steps + 1;
    dist_to_exit = sqrt(sum((Loc - SE).^2, 2));
    [~, idx_sorted] = sort(dist_to_exit);

    % calculate the force applied on each person
    Vel_2=zeros(Num_p,2);
    F1=zeros(Num_p,2);
    F2=zeros(Num_p,2);
    F3=zeros(Num_p,2); 
    F4=zeros(Num_p,2); 
    F5=zeros(Num_p,2); 
    for i = 1:Num_p
        if Mar(i)==1, continue; 
        end  
        
        %% 
        v_real = norm(Vel(i,:));
        d_i = norm(Loc(i,:) - SE);  
        d_max = sqrt(Lx^2 + (Ly + Ly2)^2);  
        %
        count = 0;
        for j = 1:Num_p
            if j==i || Mar(j)==1, continue; end
            if norm(Loc(i,:) - Loc(j,:)) <= r_density(i)
                count = count + 1;
            end
        end
        rho_i = count / (pi*r_density(i)^2);

        Ei_int = gama1*(v_max - v_real)/v_max + ...
                 gama2*(rho_max - rho_i)/rho_max + ...
                 gama3*(d_max - d_i)/d_max;

        %% 
        NSP = sum(state_type=="SP");
        NMP = sum(state_type=="MP");
        NJW = sum(state_type=="JW");
        NFB = sum(state_type=="FB");

        % 
        Ei_obs = 0;
        for j = 1:Num_p
            if Mar(j)==1 || i==j, continue; end
            if state_type(j)=="SP" || state_type(j)=="MP"
                dij = norm(Loc(i,:) - Loc(j,:));
                Ei_obs = Ei_obs + exp(-dij);
            end
        end
        if (NSP+NMP)>0
            Ei_obs = Ei_obs / (NSP+NMP);
        end

        %%
        if ~exist('contact_times','var')
            contact_times = cell(Num_p,1); 
        end

        for j = 1:Num_p
            if i == j || Mar(j) == 1, continue; end
            if (state_type(j)=="SP" || state_type(j)=="MP") && norm(Loc(i,:) - Loc(j,:)) <= ri(i)+ri(j)
                
                contact_times{i} = [contact_times{i}, steps*dt];
            end
        end
        
        % =====  Ei_direct =====
        Ei_direct = 0;
        for tk = contact_times{i}
            Ei_direct = Ei_direct + exp(-derta * (steps*dt - tk));
        end
        Ei_direct = 1 - exp(-Ei_direct);  

        Ei_ext = fai*Ei_obs + (1-fai)*Ei_direct;

        %
        ORD_idx = find(ORD);
        ORD_idx(ORD_idx == i) = [];     
        
        if isempty(ORD_idx)
            Ei_order = 0;
        else
            Ei_order = 0;
            for j = ORD_idx'
                dij = norm(Loc(i,:) - Loc(j,:));
                Ei_order = Ei_order + exp(-(dij/r0)^2);   
            end
            Ei_order = Ei_order / numel(ORD_idx);         
        end


        %% 
        E(i) = (1- beita)*(aerfa*Ei_int + (1-aerfa)*Ei_ext) + beita *(1- Ei_order);

        %% 
        x_i(i) = x_i(i) - lamada*x_i(i)*dt + E(i)*dt +  kesai_vec(i)*sqrt(dt)*randn;

        %% 
        old_state = state_type(i);
        if x_i(i) > 0.8
            new_state = "SP";
        elseif x_i(i) > 0.6
            new_state = "MP";
        elseif x_i(i) > 0.1
            new_state = "JW";
        else
            new_state = "FB";
        end

        
        if new_state ~= old_state
            switch new_state
                case "SP",  new_color = [0.8000 0 0];
                case "MP",  new_color = [0.1843 0.3333 0.5922];
                case "JW",  new_color = [0.8000 0.6000 0.0000];
                case "FB",  new_color = [0.3294 0.5098 0.2078];
            end

            state_log(end+1,:) = {steps* 18.08 / 2703,(1:Num_p)', char(old_state), char(new_state), new_color};


        end

        state_type(i) = new_state;

        last_state(i) = new_state;

        s_t(i) = 0;
        if state_type(i)=="SP" || state_type(i)=="MP"
            s_t(i) = 1;
        end

    end
         %%
        colors(state_type=="SP", :) = repmat([0.8000 0 0], sum(state_type=="SP"), 1); 
        colors(state_type=="MP", :) = repmat([0.1843 0.3333 0.5922], sum(state_type=="MP"), 1); 
        colors(state_type=="JW", :) = repmat([0.8000 0.6000 0.0000], sum(state_type=="JW"), 1); 
        colors(state_type=="FB", :) = repmat([0.3294 0.5098 0.2078], sum(state_type=="FB"), 1);
    
        %% 
        Loc_history(steps,:,:) = Loc;
        Mar_history(steps,:) = Mar;
        color_history(steps,:,:) = colors;

    
        %%
        if all(Mar==1)
            stop_simulation = true;
        end
   
    % calculate F1 to desired destination
for m = 1:Num_p
    i = idx_sorted(m);
    if Mar(i) == 1   
        continue;
    end

    if Loc(i,1) > SE(1,1)-gap_safe/2+ri(i) && Loc(i,1) < SE(1,1)+gap_safe/2-ri(i)
        d_2 = Ly - Loc(i,2);
        Vel_2(i,:) = [0,-1];  
    else
        d_2 = sqrt(sum((SE(1,:) - Loc(i,:)).^2));
        Vel_2(i,:) = (SE(1,:) - Loc(i,:)) / d_2;
    end
    dir_to_exit = Vel_2(i,:);

    front_blockers = [];
    block_angle_thresh = cos(pi/6);  
    block_dist_thresh = 2.5*ri(i);   
    for j = 1:Num_p
        if j ~= i && fallen(j) == 1
            vec_blocker = Loc(j,:) - Loc(i,:);
            dist_b = norm(vec_blocker);
            if dist_b < block_dist_thresh
                dir_b = vec_blocker / dist_b;
                if dot(dir_b, dir_to_exit) > block_angle_thresh
                    front_blockers(end+1) = j;
                end
            end
        end
    end

    if ~isempty(front_blockers)
        
        local_range = 2.5*ri(i);
        Nx_local = 7; Ny_local = 7;
        x_local = linspace(Loc(i,1)-local_range, Loc(i,1)+local_range, Nx_local);
        y_local = linspace(Loc(i,2)-local_range, Loc(i,2)+local_range, Ny_local);
        [X_local, Y_local] = meshgrid(x_local, y_local);

        occupied_local = false(size(X_local));
        for j = 1:Num_p
            if fallen(j) == 1
                dist2 = (X_local - Loc(j,1)).^2 + (Y_local - Loc(j,2)).^2;
                occupied_local(dist2 <= ri(j)^2) = true;
            end
        end

        free_idx = find(~occupied_local);
        if ~isempty(free_idx)
            exit_vec = SE(1,:) - Loc(i,:);
            free_points = [X_local(free_idx), Y_local(free_idx)];
            [~, best_idx] = max(free_points*exit_vec');  
            target = free_points(best_idx,:);

            dir_to_exit = target - Loc(i,:);
            dir_to_exit = dir_to_exit / norm(dir_to_exit);
            Vel_2(i,:) = dir_to_exit;
        else

            dir_to_exit = dir_to_exit + 0.05*randn(1,2);
            dir_to_exit = dir_to_exit / norm(dir_to_exit);
            Vel_2(i,:) = dir_to_exit;
        end
    end

    F1(i,:) = mi * (v_max * Vel_2(i,:) - Vel(i,:)) / t_i;
end

    % calculate F2 
    for i=1:Num_p
        if Mar(i)==1
            continue;
        end
      % lower wall
       niw=[0,1];
       tiw=[1,0];
       tiw1=[-1,0];
       if Loc(i,2)>= 0 && Loc(i,1)>= -Lx-ri(i) && Loc(i,1)<= -gap_safe/2 + ri(i)
           diw=Loc(i,2);
           if diw>ri(i)
                    F2(i,:)=F2(i,:)+Ai*exp((ri(i)-diw)/Bi)*niw;
                else
                    F2(i,:)=F2(i,:)+k*(ri(i)-diw)*niw+Ai*exp((ri(i)-diw)/Bi)*niw-kappa*(ri(i)-diw)*sum((Vel(i,:).*tiw1))*tiw1;
           end
       end
       if Loc(i,2)>= 0 && Loc(i,1)<= Lx +ri(i) && Loc(i,1)>= gap_safe/2-ri(i) 
           diw=Loc(i,2);
           if diw>ri(i)
                    F2(i,:)=F2(i,:)+Ai*exp((ri(i)-diw)/Bi)*niw;
                else
                    F2(i,:)=F2(i,:)+k*(ri(i)-diw)*niw+Ai*exp((ri(i)-diw)/Bi)*niw-kappa*(ri(i)-diw)*sum((Vel(i,:).*tiw))*tiw;
           end
       end
       % uper wall
       niw=[0,-1];
       tiw=[-1,0];
       if Loc(i,2)<= Ly && Loc(i,1)>= -Lx-ri(i) && Loc(i,1)<= Lx +ri(i)
           diw=Ly-Loc(i,2);
           if diw>ri(i)
                    F2(i,:)=F2(i,:)+Ai*exp((ri(i)-diw)/Bi)*niw;
                else
                    F2(i,:)=F2(i,:)+k*(ri(i)-diw)*niw+Ai*exp((ri(i)-diw)/Bi)*niw-kappa*(ri(i)-diw)*sum((Vel(i,:).*tiw))*tiw;
           end
       end
       % left wall
       niw=[1,0];
       tiw=[0,-1];
       if Loc(i,1)>= -Lx && Loc(i,2)>= 0-ri(i) && Loc(i,2)<= Ly+ri(i) 
           diw=Loc(i,1)+Lx;
           if diw>ri(i)
                    F2(i,:)=F2(i,:)+Ai*exp((ri(i)-diw)/Bi)*niw;
                else
                    F2(i,:)=F2(i,:)+k*(ri(i)-diw)*niw+Ai*exp((ri(i)-diw)/Bi)*niw-kappa*(ri(i)-diw)*sum((Vel(i,:).*tiw))*tiw;
           end
       end
       if Loc(i,1)>= -gap_safe/2 && Loc(i,1)<= gap_safe/2 && Loc(i,2)<= 0 +ri(i) 
           diw=Loc(i,1)+gap_safe/2;
           if diw>ri(i)
                    F2(i,:)=F2(i,:)+Ai*exp((ri(i)-diw)/Bi)*niw;
                else
                    F2(i,:)=F2(i,:)+k*(ri(i)-diw)*niw+Ai*exp((ri(i)-diw)/Bi)*niw-kappa*(ri(i)-diw)*sum((Vel(i,:).*tiw))*tiw;
           end
       end
       %right wall
       niw=[-1,0];
       tiw=[0,1];
       if Loc(i,1)<= Lx && Loc(i,2)>= 0-ri(i) && Loc(i,2)<= Ly+ri(i) 
           diw=Lx-Loc(i,1);
           if diw>ri(i)
                    F2(i,:)=F2(i,:)+Ai*exp((ri(i)-diw)/Bi)*niw;
                else
                    F2(i,:)=F2(i,:)+k*(ri(i)-diw)*niw+Ai*exp((ri(i)-diw)/Bi)*niw-kappa*(ri(i)-diw)*sum((Vel(i,:).*tiw))*tiw;
           end
       end
       if Loc(i,1)>= -gap_safe/2 && Loc(i,1)<= gap_safe/2 && Loc(i,2)<= 0+ri(i) 
           diw=gap_safe/2-Loc(i,1);
           if diw>ri(i)
                    F2(i,:)=F2(i,:)+Ai*exp((ri(i)-diw)/Bi)*niw;
                else
                    F2(i,:)=F2(i,:)+k*(ri(i)-diw)*niw+Ai*exp((ri(i)-diw)/Bi)*niw-kappa*(ri(i)-diw)*sum((Vel(i,:).*tiw))*tiw;
           end
       end  
    % calculate F3 with crowd
        for j=1:Num_p
            if i==j||Mar(j)==1
                continue;
            end
            rij=ri(i)+ri(j);
            dij=sqrt(sum((Loc(i,:)-Loc(j,:)).^2));
            nij=(Loc(i,:)-Loc(j,:))/dij;
            tij=[-nij(1,2),nij(1,1)];

            if s_t(i) == 0
                F3(i,:) = F3(i,:) + Ai * exp((rij - dij)/Bi) * nij;
            end
            
            if dij < rij
                F3(i,:) = F3(i,:) + k * (rij - dij) * nij;
                F3(i,:) = F3(i,:) + kappa * (rij - dij) * sum((Vel(j,:) - Vel(i,:)) .* tij) * tij;
            end

        end

         end
    
         % calculate F4        
        gamma = 200;     
        sigma = 0.2;    
        T = 6.0;        
        kappa_sync = 1.0;            
        epsilon_row = 1.5;               
        time_now = steps * dt;

        for i = 1:Num_p
            if Mar(i) == 1 || fallen(i) == 1 || ~strcmp(state_type(i), "SP")
                continue;
            end
        
            vi = Vel(i,:);
            if norm(vi) == 0
                e_push = [0, -1]; 
                dir_i = [0, -1];  
            else
                dir_i = vi / norm(vi);
              
                e_push = [0, -1];  
                min_proj_dist = inf;
                for j = 1:Num_p
                    if j == i || Mar(j) == 1
                        continue;
                    end
                    vec_ij = Loc(j,:) - Loc(i,:);
                    proj = dot(vec_ij, dir_i); 
                    if proj > 0  
                        dist = norm(vec_ij);
                        if dist < min_proj_dist
                            min_proj_dist = dist;
                            e_push = vec_ij / dist; 
                        end
                    end
                end
            end

            e_perp = [-dir_i(2), dir_i(1)]; 
            neighbor_idx = [];
        
            for j = 1:Num_p
                    if j == i || Mar(j) == 1 || ~strcmp(state_type(j), "SP")
                        continue;
                    end
                    delta_pos = Loc(j,:) - Loc(i,:);
                    if abs(dot(delta_pos, e_perp)) < epsilon_row
                        neighbor_idx(end+1) = j;
                    end
                end
            
                if ~isempty(neighbor_idx)
                    tau_mean = mean(tau(neighbor_idx));
                    tau(i) = tau(i) + kappa_sync * (tau_mean - tau(i));  
                end

                e_push = [0, -1];       
                min_proj_dist = inf;            
                for j = 1:Num_p
                    if j == i || Mar(j) == 1
                        continue;
                    end
                    vec_ij = Loc(j,:) - Loc(i,:);
                    proj = dot(vec_ij, dir_i);
                    if proj > 0  
                        dist = norm(vec_ij);
                        if dist < min_proj_dist
                            min_proj_dist = dist;
                            e_push = vec_ij / dist;
                        end
                    end
                end
            
                %% 
                mod_sin = 1 + sigma * sin(2 * pi / T * (time_now - tau(i)));
                F4(i,:) = gamma * E(i) * mod_sin * e_push;


        end
  
                F4_total = sum(sqrt(sum(F4.^2, 2)));
                F4_total_history(steps) = F4_total;
               
                omega_history(steps, :) = omega';
                tau_history(steps, :) = tau';
        omega_threshold = 0.25;  
        delta_t = dt;           
        
        pushed_flag = zeros(Num_p,1);  
    
        F5 = zeros(size(F4));
        pushed_flag = zeros(Num_p,1);
        
        for i = 1:Num_p
            if Mar(i) == 1 || fallen(i) == 1 || ~strcmp(state_type(i), "SP")
                continue;
            end
        
            normF4 = norm(F4(i,:));
            if normF4 < 1e-6
                continue;
            end
            e_push = F4(i,:) / normF4;
        
            min_dist = inf;
            j = -1;
            for jj = 1:Num_p
                if jj == i || Mar(jj) == 1
                    continue;
                end
                vec_ij = Loc(jj,:) - Loc(i,:);
                proj = dot(vec_ij, e_push);
                if proj > 0
                    dist = norm(vec_ij);
                    if dist < min_dist
                        min_dist = dist;
                        j = jj;
                    end
                end
            end
            
            if j == -1 || j == i
                continue;
            end
            
            fjk = normF4;
            omega(j) = fjk * delta_t / (mi * Lk(j));
            theta(j) = 0;
            pushed_flag(j) = 1;
        
            F5(j,:) = F4(i,:);
        
            prev = j;
            max_chain = 5;
        
            for chain = 1:max_chain
                e_dir = Vel(prev,:) / (norm(Vel(prev,:)) + 1e-9);
                min_dist = inf;
                next = -1;
                for jj = 1:Num_p
                    if jj == prev || Mar(jj) == 1 || pushed_flag(jj) == 1
                        continue;
                    end
                    vec = Loc(jj,:) - Loc(prev,:);
                    proj = dot(vec, e_dir);
                    if proj > 0
                        dist = norm(vec);
                        if dist < min_dist
                            min_dist = dist;
                            next = jj;
                        end
                    end
                end
        
                if next == -1
                    break;
                end
        
                d_jk = norm(Loc(next,:) - Loc(prev,:));
                L_k_val = Lk(next);
                if d_jk <= L_k_val
                    theta_c = asin(d_jk / L_k_val);
                else
                    theta_c = 0;
                end
        
                if abs(theta(prev)) < theta_c
                    break;
                end
        
                v_kc = Lk(prev) * omega(prev);
                fjk_chain = mi * v_kc / delta_t;
        
                F5(next,:) = fjk_chain * e_dir;
        
                omega(next) = fjk_chain * delta_t / (mi * L_k_val);
        
                alpha_k = (mi * g * (L_k_val/2) * sin(theta(prev)) - Kk(next) * theta(prev) - Dk(next) * omega(prev)) / Ik(next);
                omega(next) = omega(next) + alpha_k * delta_t;
                theta(next) = theta(prev) + omega(next) * delta_t;
        
                pushed_flag(next) = 1;
        
                if abs(omega(next)) < omega_threshold
                    break;
                end
        
                prev = next;
            end
        end

F5_mag = sqrt(sum(F5.^2, 2));
sum_F3 = sqrt(sum(F3.^2, 2));
t = steps * dt;

arg1 = max(F5_mag + sum_F3 + 1660.03, 0);
arg2 = max(t + 7.28, 0);
R = 5.85e-3 * (log(arg1).^3.17) .* (log(arg2).^0.43) ...
    - 0.16e-3 * (F5_mag + sum_F3) - 4.94;
R = min(R, 5);

c = 0.1; kE = 0.5; kf = 0.005; R_threshold = 4;

fell_due_to_push = zeros(Num_p,1);
SP_active = find(state_type=="SP" & Mar==0 & fallen==0);

if ~isempty(SP_active) && any(vecnorm(F4,2,2) > 1e-9)
    for i = SP_active'
        if fallen(i), continue; end
        if F5_mag(i) <= 0, continue; end

        space_ok = probeSpaceAvailable(i, Loc, F5, ri, Mar);
        if space_ok == 0
            continue;
        end

        excess_force = max(0, F5_mag(i) - 245);
        P_fall = c * kE * E(i) * (1 - exp(-kf * excess_force));

        if rand < P_fall 
            fallen(i) = 1;
            fell_due_to_push(i) = 1;
            colors(i,:) = [0 0 0];
            Vel(i,:) = [0 0];
        end
         if R(i) >= R_threshold
            fallen(i) = 1;
            colors(i,:) = [0 0 0];
            Vel(i,:) = [0 0];
        end
    end
end


%%
F = F1 + F2 + F3 + F4 + F5;
for i = 1:Num_p
    if ORD(i)  
        Vel(i,:) = [0,0];
        continue;
    end
    if fallen(i) == 0
        Vel(i,:) = Vel(i,:) + F(i,:)/mi * dt;
        Loc(i,:) = Loc(i,:) + Vel(i,:)*dt;
    else
        Vel(i,:) = [0,0];
    end
end

for i = 1:Num_p
    if Loc(i,2) < -Ly2
        Mar(i) = 1;
    end
end

Record_steps = [steps*dt_real*ones(Num_p,1), (1:Num_p)', sqrt(sum(Vel.^2, 2)), Loc];
Record_steps(Mar==1,:) = [];
Record = [Record; Record_steps];

Loc_history(steps,:,:)   = Loc;
Mar_history(steps,:)     = Mar;
color_history(steps,:,:) = colors;
F4_mag_history(steps, :) = sqrt(sum(F4.^2, 2));
F5_mag_history(steps, :) = sqrt(sum(F5.^2, 2));

if min(Mar) == 1
    break;
end
total_steps = size(color_history, 1);
% 
if mod(steps, 500) == 0   
    update_plot(ped_handles, text_handles, Loc, ri, colors, Mar, ORD);
    title(sprintf('Evacuation (t = %.2f s)', steps * 18.08 / 2703));
    drawnow limitrate nocallbacks;
end


%% 
max_domino_steps = 5; 

current_layer = find(fallen == 1);  
step_domino = 0;

while ~isempty(current_layer) && step_domino < max_domino_steps
    new_fallen = fallen;  
    newly_black = [];     
    
    candidates = find(fallen == 0 & Mar == 0);  
    if isempty(candidates)
        break;
    end

    for i = current_layer'
        loc_i = Loc(i, :);
        r_i   = ri(i);

  
        for j = candidates'
            if j == i
                continue;
            end

            loc_j = Loc(j,:);
            r_j   = ri(j);


            vec_ij = loc_i - loc_j;  
            dist_ij = norm(vec_ij);

            if dist_ij > (r_i + r_j)
                continue; 
            end

            if norm(Vel(j,:)) < 1e-6
                continue;
            end

            if norm(loc_j - SE) < 1.5 * r_j
                continue;
            end

            vec_ij = Loc(j,:) - Loc(i,:);   
            vec_ij = vec_ij(:)';            
            if dot(Vel(j,:), vec_ij) < 0
                new_fallen(j) = 1;
                colors(j,:) = [0 0 0];
                Vel(j,:)    = [0 0];
                newly_black(end+1) = j;
            end
        end
    end

    if isempty(newly_black)
        break;
    end

    fallen = new_fallen;
    current_layer = unique(newly_black);

    step_domino = step_domino + 1;
end

total_steps = size(color_history,1);
for j = 1:Num_p
    if fallen(j) == 1
        color_history(steps:total_steps, j, :) = repmat([0 0 0], total_steps - steps + 1, 1);
    end
end
fallen_history(steps,:) = fallen';

    if sum(fallen)/Num_p >= 0.3
        fprintf('跌倒人数达到30%%，仿真停止\n');
        stop_simulation = true;
    end
    if min(Mar) == 1
        fprintf('所有人已逃生，仿真停止\n');
        stop_simulation = true;
    end
%% 
non_manager_idx = find(~ORD);
if ~isempty(non_manager_idx) && all(Mar(non_manager_idx) == 1)
    disp('所有人都疏散。');  
    stop_simulation = true;
    break;
end

active_non_managers = find(fallen == 0 & Mar == 0 & ~ORD); 
if isempty(active_non_managers) || all(vecnorm(Vel(active_non_managers,:), 2, 2) < 1e-3)
    disp('所有非管理者无法向出口移动，提前结束仿真。');
    stop_simulation = true;
    break;
end


exit_left  = SE(1) - gap_safe/2;
exit_right = SE(1) + gap_safe/2;
exit_y     = SE(2); 

fallen_at_exit = find(fallen == 1 & ...
    Loc(:,1) + ri > exit_left & ...
    Loc(:,1) - ri < exit_right & ...
    Loc(:,2) - ri < exit_y + 2*ri); 

blocked = false;

if ~isempty(fallen_at_exit)
   
    Nx = 50; Ny = 50; 
    x_grid = linspace(exit_left, exit_right, Nx);
    y_grid = linspace(exit_y - 2, exit_y + 2, Ny); 
    [X, Y] = meshgrid(x_grid, y_grid);
    occupied = false(size(X));

    for k = 1:length(fallen_at_exit)
        i = fallen_at_exit(k);
        dist2 = (X - Loc(i,1)).^2 + (Y - Loc(i,2)).^2;
        occupied(dist2 <= ri(i)^2) = true;
    end

    visited = false(size(occupied));

    queue = find(Y(1,:) >= exit_y & ~occupied(1,:)); 
    visited(1, queue) = true;

    while ~isempty(queue)
        [row, col] = ind2sub(size(occupied), queue(1));  
        queue(1) = [];

        neighbors = [row-1, col; row+1, col; row, col-1; row, col+1];
        for n = 1:size(neighbors,1)
            r = neighbors(n,1);
            c = neighbors(n,2);
            if r >= 1 && r <= Ny && c >= 1 && c <= Nx
                if ~visited(r,c) && ~occupied(r,c)
                    visited(r,c) = true;
                    queue(end+1) = sub2ind(size(occupied), r, c);
                end
            end
        end
    end

    reachable = false;
    for i = active_people'
      
        [~, ix] = min(abs(x_grid - Loc(i,1)));
        [~, iy] = min(abs(y_grid - Loc(i,2)));
        if visited(iy, ix)
            reachable = true;
            break;
        end
    end

    if ~reachable
        blocked = true;
    end
end

if blocked
    disp('出口被跌倒行人堵死，仿真结束。');
    stop_simulation = true;
end

steps_end = steps; 

end

figure;
hold on;

agitators = find(strcmp(state_type, "SP"));
num_agitators = length(agitators);
color_map = lines(num_agitators);

h1 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.8000 0 0], 'MarkerEdgeColor', [0.8000 0 0]); 
h2 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.1843 0.3333 0.5922], 'MarkerEdgeColor', [0.1843 0.3333 0.5922]);
h3 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.8000 0.6000 0.0000], 'MarkerEdgeColor', [0.8000 0.6000 0.0000]);
h4 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.3294 0.5098 0.2078], 'MarkerEdgeColor', [0.3294 0.5098 0.2078]); 
h5 = plot(nan, nan, 'o', 'MarkerFaceColor', [0,0,0], 'MarkerEdgeColor', [0,0,0]); 
h6 = plot(nan,nan,'^','MarkerFaceColor',[1,0.5,0],...
          'MarkerEdgeColor','k'); 
legend([h1,h2,h3,h4,h5,h6], {'SP','MP','JW','FB','Fallen/Injured','Manager'}, 'Location','Northwest');


axis equal
axis([-Lx-3, Lx+3, -Ly2-3, Ly+3]);
xlabel('X Position (m)');
ylabel('Y Position (m)');
set(gca, 'FontSize', 6);

function [ped_handles, text_handles, hLegend] = init_plot(Num_p, Loc, state_type, ri, Lx, Ly, Ly2, gap_safe, color_init, ORD)
    figure;
    hold on;
    axis equal
    axis([-Lx-1, Lx+1, -Ly2-1, Ly+3]);
    axis off;

    Lo_x = [gap_safe/2, gap_safe/2, Lx, Lx, -Lx, -Lx, -gap_safe/2, -gap_safe/2];
    Lo_y = [-Ly2, 0, 0, Ly, Ly, 0, 0, -Ly2];
    plot(Lo_x, Lo_y, '-k', 'LineWidth', 2);

    h1 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.8000 0 0], 'MarkerEdgeColor', [0.8000 0 0]); 
    h2 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.1843 0.3333 0.5922], 'MarkerEdgeColor', [0.1843 0.3333 0.5922]); 
    h3 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.8000 0.6000 0.0000], 'MarkerEdgeColor', [0.8000 0.6000 0.0000]); 
    h4 = plot(nan, nan, 'o', 'MarkerFaceColor', [0.3294 0.5098 0.2078], 'MarkerEdgeColor', [0.3294 0.5098 0.2078]); 
    h5 = plot(nan, nan, 'o', 'MarkerFaceColor', [0,0,0], 'MarkerEdgeColor', [0,0,0]);
   h6 = plot(nan,nan,'^','MarkerFaceColor',[1,0.5,0],...
          'MarkerEdgeColor','k'); 
   legend([h1,h2,h3,h4,h5,h6], {'SP','MP','JW','FB','Fallen/Injured','Manager'}, 'Location','Northwest');

    hLegend =legend([h1, h2, h3, h4,h5,h6], {'SP','MP','JW','FB','Fallen/Injured','Manager'});
    set(hLegend, 'FontSize', 8);
    hLegend.ItemTokenSize = [10 10];

    ax = gca;
    xlim_vals = get(ax, 'XLim');
    ylim_vals = get(ax, 'YLim');

    x_data = -Lx;  
    y_data = Ly;   

    x_norm = (x_data - xlim_vals(1)) / (xlim_vals(2) - xlim_vals(1));
    y_norm = (y_data - ylim_vals(1)) / (ylim_vals(2) - ylim_vals(1));

    pos = get(hLegend, 'Position');

    new_x = max(0, min(1 - pos(3), x_norm));
    new_y = max(0, min(1 - pos(4), y_norm - pos(4)));

    fig = gcf;
    original_units = get(fig, 'Units');
    set(fig, 'Units', 'centimeters');
    fig_pos = get(fig, 'Position'); 
    set(fig, 'Units', original_units);

    dx_norm = 3 / fig_pos(3);  
    dy_norm = 3 / fig_pos(4);  
    dy_up_norm = 2.4 / fig_pos(4); 

    new_x = new_x + dx_norm + 0.145;
    new_y = new_y - dy_norm + dy_up_norm + 0.065;

    scale_factor = 0.2; 
    new_width = pos(3) * scale_factor;
    new_height = pos(4) * scale_factor;

    new_x = max(0, min(1 - new_width, new_x));
    new_y = max(0, min(1 - new_height, new_y));

    set(hLegend, 'Position', [new_x, new_y, new_width, new_height]);

    x_min = -Lx - 1;
    x_max = Lx + 1;
    y_min = -Ly2 - 1;
    y_max = Ly + 1;

    ped_handles = gobjects(Num_p,1);
    text_handles = gobjects(Num_p,1);

    for i = 1:Num_p
        x = Loc(i,1);
        y = Loc(i,2);

        if nargin >= 9 && ~isempty(color_init)
            face_color = color_init(i,:);
        else
            switch state_type(i)
                case "FB", face_color = [0.3294 0.5098 0.2078];
                case "SP", face_color = [0.8000 0 0];
                case "JW", face_color = [0.8000 0.6000 0.0000];
                case "MP", face_color = [0.1843 0.3333 0.5922];
                otherwise, face_color = [0.5,0.5,0.5];
            end
        end

        if ORD(i)
        ped_handles(i) = patch(x + ri(i)*[0 -1 1], ...
                               y + ri(i)*[1 -1 -1], ...
                               [1 0.5 0], ...     
                               'EdgeColor','k', 'LineWidth',1.2);
        else
        ped_handles(i) = rectangle('Position',[x-ri(i),y-ri(i),2*ri(i),2*ri(i)],...
                                   'Curvature',[1,1],...
                                   'FaceColor',face_color,...
                                   'EdgeColor','none',...
                                   'LineWidth',1.2);
        end

        set(ped_handles(i), 'HandleVisibility', 'off');

        if x >= x_min && x <= x_max && y >= y_min && y <= y_max
    if ORD(i)
       
        scale_factor = 1.5; 
        x_text = x;
        y_text = y - 0.3 * scale_factor * ri(i);  
    else
        
        x_text = x;
        y_text = y;
    end

    text_handles(i) = text(x_text, y_text, num2str(i), ...
                           'HorizontalAlignment','center', ...
                           'VerticalAlignment','middle', ...
                           'Color','w', ...
                           'FontWeight','bold', ...
                           'FontSize',8);
else
    text_handles(i) = text(nan, nan, '', 'Visible','off');
end

    end

    hold off;
end

function update_plot(ped_handles, text_handles, Loc, ri, color_frame, Mar_frame, ORD)
    Num_p = length(ped_handles);

    for i = 1:Num_p
        x = Loc(i,1);
        y = Loc(i,2);

        if Mar_frame(i) == 1
           
            set(ped_handles(i), 'Visible', 'off');
            set(text_handles(i), 'Visible', 'off');
            continue;
        end

        
        set(ped_handles(i), 'Visible', 'on');
        set(text_handles(i), 'Visible', 'on');

        if ORD(i)            
            set(ped_handles(i), 'FaceColor', [1 0.5 0], 'EdgeColor','k');           
            continue;
        else
            
            set(ped_handles(i), 'Position', [x-ri(i), y-ri(i), 2*ri(i), 2*ri(i)]);
            set(text_handles(i), 'Position', [x, y]);
           
            if Mar_frame(i) == 2
                
                face_color = [0 0 0];
            else
                face_color = squeeze(color_frame(i, :))';
            end
            set(ped_handles(i), 'FaceColor', face_color, 'EdgeColor', face_color);
        end
    end
    drawnow;
end

%% 

if ~exist('dt_real','var') || ~isscalar(dt_real) || dt_real<=0
    dt_real = 18.08/2703;
end

run_tag = datestr(now,'yyyymmdd_HHMMSS');
outdir  = fullfile(pwd, ['frames_' run_tag]);
if ~exist(outdir, 'dir'), mkdir(outdir); end
save_png = @(fh, name) exportgraphics(fh, fullfile(outdir, name), ...
    'Resolution', 300, 'BackgroundColor','white');

Loc0   = squeeze(Loc_history(1,:,:));
color0 = squeeze(color_history(1,:,:));

[ped_handles, text_handles, hLegend] = init_plot(Num_p, Loc0, state_type, ...
    ri, Lx, Ly, Ly2, gap_safe, color0, ORD);
fig = gcf; set(fig,'Visible','off');                 
hTitle = title(sprintf('Time = %.1f s', 0));
pos = get(hTitle,'Position'); pos(2) = Ly + 0.25; set(hTitle,'Position',pos);
save_png(fig, sprintf('frame_%05d.png', 1));
close(fig);

last_fallen = zeros(Num_p,1);
if exist('fallen_history','var') && ~isempty(fallen_history)
    last_fallen = fallen_history(1,:)';
end

eps_sec = dt_real/2; 

for step_to_plot = 2:steps_end
    Loc_curr    = squeeze(Loc_history(step_to_plot,:,:));
    color_frame = squeeze(color_history(step_to_plot,:,:));
    Mar_frame   = Mar_history(step_to_plot, :);
    fallen_now  = fallen_history(step_to_plot, :)';   

    real_time       = step_to_plot * dt_real;
    is_whole_second = abs(real_time - round(real_time)) < eps_sec;
    is_last_step    = (step_to_plot == steps_end);

    if is_whole_second || is_last_step
        [ped_handles, text_handles, hLegend] = init_plot(Num_p, Loc_curr, state_type, ...
            ri, Lx, Ly, Ly2, gap_safe, color_frame, ORD);
        fig = gcf; set(fig,'Visible','off');
        update_plot(ped_handles, text_handles, Loc_curr, ri, color_frame, Mar_frame, ORD);

        hTitle = title(sprintf('Time = %.1f s', round(real_time,1)));
        pos = get(hTitle,'Position'); pos(2) = Ly + 0.25; set(hTitle,'Position',pos);

        fname = sprintf('frame_%04ds.png', round(real_time));
        save_png(fig, fname);
        close(fig);
    end

    newly_fallen = find(fallen_now==1 & last_fallen==0);
    if ~isempty(newly_fallen)
        [ped_handles, text_handles, hLegend] = init_plot(Num_p, Loc_curr, state_type, ...
            ri, Lx, Ly, Ly2, gap_safe, color_frame, ORD);
        fig = gcf; set(fig,'Visible','off');
        update_plot(ped_handles, text_handles, Loc_curr, ri, color_frame, Mar_frame, ORD);

        hTitle = title(sprintf('Time = %.1f s', real_time));
        pos = get(hTitle,'Position'); pos(2) = Ly + 0.25; set(hTitle,'Position',pos);

        fname = sprintf('frame_new_fallen_step_%05d.png', step_to_plot);
        save_png(fig, fname);
        close(fig);
    end

    last_fallen = fallen_now;
end

fprintf('截图已保存到文件夹：%s\n', outdir);
%%
if ~exist('dt_real','var') || ~isscalar(dt_real) || dt_real<=0
    dt_real = dt; 
end

t_total   = steps_end * dt_real;
t_seconds = (0:ceil(t_total))';   
S         = numel(t_seconds);

mask_track = ~ORD;                 

red_ne    = zeros(S,1);
blue_ne   = zeros(S,1);
yellow_ne = zeros(S,1);
green_ne  = zeros(S,1);
black_ne  = zeros(S,1);
total_ne  = zeros(S,1);           

for si = 1:S
    t   = t_seconds(si);
    idx = round(t / dt_real);
    if idx < 1, idx = 1; end
    if idx > steps_end, idx = steps_end; end

    Mar_frame   = Mar_history(idx,:).';                 
    mask_track  = ~ORD(:);                              
    color_frame = squeeze(color_history(idx,:,:));     
    if size(color_frame,2) ~= 3                         
        color_frame = color_frame.';                    
    end

    in_arena = (Mar_frame == 0) & mask_track;           

    if any(in_arena)
        cf = color_frame(in_arena, :);                  
    else
        cf = zeros(0,3);
    end

    is_red    = (cf(:,1) > 0.9 & cf(:,2) < 0.2 & cf(:,3) < 0.2);
    is_blue   = (cf(:,1) < 0.2 & cf(:,2) < 0.2 & cf(:,3) > 0.9);
    is_yellow = (cf(:,1) > 0.9 & cf(:,2) > 0.9 & cf(:,3) < 0.2);
    is_green  = (cf(:,1) < 0.2 & cf(:,2) > 0.9 & cf(:,3) < 0.2);
    is_black  = (cf(:,1) < 0.2 & cf(:,2) < 0.2 & cf(:,3) < 0.2);

    red_ne(si)    = sum(is_red);
    blue_ne(si)   = sum(is_blue);
    yellow_ne(si) = sum(is_yellow);
    green_ne(si)  = sum(is_green);
    black_ne(si)  = sum(is_black);
    total_ne(si)  = sum(in_arena);                      
end

fig = figure('Color','w'); hold on; grid on;
plot(t_seconds, red_ne,    '-r', 'LineWidth',1.5);
plot(t_seconds, blue_ne,   '-b', 'LineWidth',1.5);
plot(t_seconds, yellow_ne, '-y', 'LineWidth',1.5);
plot(t_seconds, green_ne,  '-g', 'LineWidth',1.5);
plot(t_seconds, black_ne,  '-k', 'LineWidth',1.8);
xlabel('Time (s)'); ylabel('Not evacuated (#)');
title('未疏散人数（按颜色，每秒，默认不含管理者）');
legend({'Red (SP)','Blue (MP)','Yellow (JW)','Green (FB)','Black (Fallen)'}, 'Location','NorthWest');
saveas(fig, fullfile(pwd,'NotEvacuated_ByColor_PerSecond.png'));
close(fig);

% —— 导出 Excel —— 
filename_ne = fullfile(pwd,'NotEvacuated_ByColor_PerSecond.xlsx');
T_ne = table(t_seconds, red_ne, blue_ne, yellow_ne, green_ne, black_ne, total_ne, ...
    'VariableNames', {'Time_s','Red_SP','Blue_MP','Yellow_JW','Green_FB','Black_Fallen','Total_NotEvacuated'});
sheetName = datestr(now,'yyyymmdd_HHMMSS');
writetable(T_ne, filename_ne, 'Sheet', sheetName);
fprintf('未疏散人数(按颜色)已保存到：%s（Sheet=%s）\n', filename_ne, sheetName);

%% 
Nx = 50;  
Ny = 50;  
x_edges = linspace(-Lx, Lx, Nx+1);
y_edges = linspace(-Ly2, Ly, Ny+1);

x_centers = (x_edges(1:end-1)+x_edges(2:end))/2;
y_centers = (y_edges(1:end-1)+y_edges(2:end))/2;
[X_grid, Y_grid] = meshgrid(x_centers, y_centers);

F_total_grid = zeros(Ny, Nx);  
counts_grid = zeros(Ny, Nx);  

for step_idx = 1:steps_end
    Loc_curr = squeeze(Loc_history(step_idx,:,:));   
    F4_curr = squeeze(F4_mag_history(step_idx,:));   
    F5_curr = squeeze(F5_mag_history(step_idx,:));   
    F_combined = F4_curr + F5_curr;  

    for p = 1:Num_p
        x = Loc_curr(p,1);
        y = Loc_curr(p,2);

        ix = find(x >= x_edges(1:end-1) & x < x_edges(2:end));
        iy = find(y >= y_edges(1:end-1) & y < y_edges(2:end));

        if ~isempty(ix) && ~isempty(iy)
            F_total_grid(iy, ix) = F_total_grid(iy, ix) + F_combined(p);
            counts_grid(iy, ix) = counts_grid(iy, ix) + 1;
        end
    end
end

avg_F_grid = F_total_grid ./ max(counts_grid,1);  
avg_F_grid(counts_grid==0) = NaN;  

%% 
manager_ids = find(ORD); 
fill_radius = 2;         

for m = manager_ids'
    x_m = round(interp1(x_centers, 1:length(x_centers), Loc(m,1), 'nearest', 'extrap'));
    y_m = round(interp1(y_centers, 1:length(y_centers), Loc(m,2), 'nearest', 'extrap'));

    for dx = -fill_radius:fill_radius
        for dy = -fill_radius:fill_radius
            xi = x_m + dx;
            yi = y_m + dy;

            if xi>=1 && xi<=Nx && yi>=1 && yi<=Ny
                if isnan(avg_F_grid(yi, xi))
                    
                    x_min = max(1, xi-1);  x_max = min(Nx, xi+1);
                    y_min = max(1, yi-1);  y_max = min(Ny, yi+1);

                    neighbor_vals = avg_F_grid(y_min:y_max, x_min:x_max);
                    neighbor_vals = neighbor_vals(~isnan(neighbor_vals));

                    if ~isempty(neighbor_vals)
                        avg_F_grid(yi, xi) = mean(neighbor_vals);
                    else
                        avg_F_grid(yi, xi) = 0;
                    end
                end
            end
        end
    end
end

%% 
avg_F_grid_filled = avg_F_grid;         
occ_alpha = ~isnan(avg_F_grid_filled);    

%%
fig = figure('Color','w'); ax = axes(fig); hold(ax,'on');
set(ax,'YDir','normal');                   

h = imagesc(ax, x_centers, y_centers, avg_F_grid_filled);
set(h, 'AlphaData', occ_alpha);
colormap(ax, jet);

caxis(ax, [0 120]);                       
cb = colorbar(ax);
cb.Ticks = [20 40 60 80 100];                
cb.TickDirection = 'out';

pos = cb.Position;     
pos(2) = pos(2) + 0.2;  
pos(4) = pos(4) * 0.8; 
cb.Position = pos;

Lo_x = [gap_safe/2, gap_safe/2, Lx, Lx, -Lx, -Lx, -gap_safe/2, -gap_safe/2];
Lo_y = [-Ly2,       0,          0,  Ly,  Ly,  0,            0,        -Ly2];
plot(ax, Lo_x, Lo_y, '-k', 'LineWidth', 2);

axis(ax,'equal');
xlim(ax,[-Lx-0.5, Lx+0.5]);
ylim(ax,[-Ly2-0.5, Ly+0.5]);
axis(ax,'off'); grid(ax,'off');

exportgraphics(fig, 'Crowd_Shoving_Intensity_Map.png', 'Resolution', 300, 'BackgroundColor','white');


%% 
filename_heatmap = fullfile(pwd, 'Crowd_Shoving_Intensity_AllRuns.xlsx');

row_headers = arrayfun(@(y) sprintf('y=%.2f', y), y_centers, 'UniformOutput', false);
col_headers = arrayfun(@(x) sprintf('x=%.2f', x), x_centers, 'UniformOutput', false);

T = array2table(avg_F_grid, ...
    'RowNames', row_headers, ...
    'VariableNames', matlab.lang.makeValidName(col_headers));

sheetName = datestr(now,'yyyymmdd_HHMMSS');
writetable(T, filename_heatmap, 'Sheet', sheetName, 'WriteRowNames', true);

fprintf('本次仿真热力图矩阵已保存到 Excel 文件 %s，Sheet = %s\n', filename_heatmap, sheetName);

function space_ok = probeSpaceAvailable(i, Loc, F5, ri, Mar)

eps0 = 1e-12;

pi_pos = Loc(i,:);

Fi = F5(i,:);
if norm(Fi) < 1e-9
    space_ok = 0; 
    return;
end
ei_chain = Fi / (norm(Fi) + eps0);

p_probe = pi_pos + 2*ri(i)*ei_chain;

space_ok = 1;

Num_p = size(Loc,1);
for j = 1:Num_p
    if j == i, continue; end
    if Mar(j) == 1, continue; end  

    pj = Loc(j,:);
    if norm(pj - p_probe) <= (ri(i) + ri(j))
        space_ok = 0;
        return;
    end
end

end