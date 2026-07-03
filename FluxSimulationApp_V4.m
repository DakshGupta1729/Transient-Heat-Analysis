function FluxSimulationApp_V4()
    
    %% Parameters 
    L = 0.20;           % Plate length (20 cm)
    t_z = 0.0008;       % Thickness (0.8 mm)
    rho = 2700;         % Density of Al (kg/m3)
    cp = 900;           % Specific heat of Al (J/kgK)
    k = 205;            % Thermal conductivity of Al (W/mK)
    alpha = k / (rho * cp); 
    g = 9.81;
    
    % Radiation & Air Properties (for Dynamic Convection)
    eps = 0.95;         
    sigma = 5.67e-8;    
    T_inf = 32.6;       % Ambient Temp 
    

    beta = 1 / (T_inf + 273.15);
    nu = 1.6e-5;        % Kinematic viscosity of air
    alpha_air = 2.2e-5; % Thermal diffusivity of air
    k_air = 0.026;      % Thermal conductivity of air
    L_c = L / 4;        % Characteristic length for horizontal square plate
    
    % Heater Physical Properties
    V = 20; I = 0.22;   
    P_total = V * I;            % 4.4 W Electrical input
    
    % nearly 43% of heat is lost through back-insulation and wires
    eta = 0.58;                 % 57% forward efficiency (approx 2.5 Watts)
    P_elec = P_total * eta;     
    
    % Tuned physical parameters
    C_heater = 1.8;     % m.cp Thermal mass of heater 
    R_tc = 4.5;         % Contact resistance interface 
    
    %% Grid Setup 
    Nx = 81; Ny = 81;   % 81x81 nodes (dx = 2.5 mm)
    dx = L / (Nx-1);    
    dy = dx;
    N_nodes = Nx * Ny;
    
    x = linspace(-L/2, L/2, Nx);
    y = linspace(-L/2, L/2, Ny);
    [X, Y] = meshgrid(x, y);
    
    % Heater Mask (12x15 mm)  Nodes that directly recieve Source heat flux
    heater_mask = (abs(X) <= 0.006) & (abs(Y) <= 0.0075);   %nodes above heater are 1s, rest 0
    heater_idx = find(heater_mask); % 1D indices for vector math
    A_heater_eff = sum(heater_mask(:)) * dx * dy;   %Effecticve area of heater
    
    %% 3. Construct Sparse Laplacian Matrix (Implicit Solver) 
    f = uifigure('Position',[500 500 300 100]);
    d = uiprogressdlg(f, 'Title', 'Building IMEX Solver', 'Message', 'Assembling Sparse Matrices...');
    
    L_mat = sparse(N_nodes, N_nodes);
    for i = 1:Nx
        for j = 1:Ny
            idx = (j-1)*Nx + i;
            L_mat(idx, idx) = -4;
            % Adiabatic Boundaries 
            if i > 1,  L_mat(idx, idx-1) = 1; else, L_mat(idx, idx) = L_mat(idx, idx) + 1; end 
            if i < Nx, L_mat(idx, idx+1) = 1; else, L_mat(idx, idx) = L_mat(idx, idx) + 1; end 
            if j > 1,  L_mat(idx, idx-Nx) = 1; else, L_mat(idx, idx) = L_mat(idx, idx) + 1; end 
            if j < Ny, L_mat(idx, idx+Nx) = 1; else, L_mat(idx, idx) = L_mat(idx, idx) + 1; end 
        end
    end
    L_mat = L_mat / (dx^2);
    
    %% 4. Pre-Compute Transient PDE 
    t_max = 1200;       
    dt = 1.0; 
    
    % Semi-Implicit Matrix: (I - dt * alpha * Laplacian)
    A_imp = speye(N_nodes) - (dt * alpha * L_mat);
    % Decompose for ultra-fast solving inside the loop
    dA = decomposition(A_imp);
    
    T_vec = T_inf * ones(N_nodes, 1);
    T_history = zeros(Nx, Ny, t_max + 1);
    T_history(:,:,1) = reshape(T_vec, Nx, Ny);
    
    T_heater_block = T_inf; % Initial heater temperature
    
    d.Message = 'Solving Implicit Time Steps...';
    
    for t_sec = 1:t_max
        % Coupled Heater ODE
        % Calculated average temperature of the plate exactly under the heater
        T_plate_under_heater = mean(T_vec(heater_idx));
        
        % heat flowing across the contact resistance interface
        Q_into_plate = (T_heater_block - T_plate_under_heater) / R_tc;
        
        % Updates Heater Block Temperature (Lumped Capacitance)
        T_heater_block = T_heater_block + dt * (P_elec - Q_into_plate) / C_heater;
        
        % Dynamic Convection & Radiation 
        T_grid = reshape(T_vec, Nx, Ny);
        delta_T = max(T_grid - T_inf, 0); % Prevent negative buoyancy
        
        % Rayleigh & Nusselt Number Correlation for Horizontal Plate
        Ra = g * beta .* delta_T * (L_c^3) / (nu * alpha_air);
        Nu = 0.54 * (Ra.^0.25);
        h_dyn = max(5.0, Nu * k_air / L_c); % Floor h at 5 W/m2K
        
        Q_conv = h_dyn .* (T_grid - T_inf) / (rho * cp * t_z);
        Q_rad = eps * sigma * ((T_grid+273.15).^4 - (T_inf+273.15).^4) / (rho * cp * t_z);
        
        % 3. Source Vector
        Q_flux_grid = zeros(Nx, Ny);
        Q_flux_grid(heater_mask) = Q_into_plate / (A_heater_eff * rho * cp * t_z);
        
        S_vec = reshape(Q_flux_grid - Q_conv - Q_rad, N_nodes, 1);
        
        % 4.  Implicit Matrix Solve
        % T^(n+1) = A \ (T^n + dt * Source)
        T_vec = dA \ (T_vec + dt * S_vec);
        
        T_history(:,:,t_sec+1) = reshape(T_vec, Nx, Ny);
        
        if mod(t_sec, 200) == 0
            d.Value = t_sec / t_max;
        end
    end
    close(f);
    
    %% 5. Building UI 
    fig = uifigure('Name', 'PDE V4 (Implicit & Coupled Physics)', 'Position', [100 100 1200 650]);
    
    ax1 = uiaxes(fig, 'Position', [50 150 550 450]);
    colormap(ax1, 'hot'); 
    
    ax2 = uiaxes(fig, 'Position', [650 150 500 450]);
    hold(ax2, 'on'); grid(ax2, 'on');
    
    % LOAD EXPERIMENTAL DATA 
    try
        exp_data = readtable('processed_temperature_data.xlsx','VariableNamingRule', 'preserve');
        t_exp = exp_data{:, 1};       
        T_exp = exp_data{:, 2:6}; 
    catch
        warning('Could not load experimental data for plotting. Make sure CSV name is exactly correct.');
        t_exp = []; T_exp = [];
    end

    % Plot simulated sensors (Solid Lines)
    time_vector = 0:t_max;
    sim_T1 = squeeze(T_history(41, 41, :));
    sim_T2 = squeeze(T_history(41, 49, :));
    sim_T3 = squeeze(T_history(41, 57, :));
    sim_T4 = squeeze(T_history(41, 65, :));
    sim_T5 = squeeze(T_history(41, 73, :));
    
    plot(ax2, time_vector, sim_T1, 'r-', 'LineWidth', 2, 'DisplayName', 'Sim T1 (Center)');
    plot(ax2, time_vector, sim_T2, 'g-', 'LineWidth', 2, 'DisplayName', 'Sim T2 (r=2cm)');
    plot(ax2, time_vector, sim_T3, 'b-', 'LineWidth', 2, 'DisplayName', 'Sim T3 (r=4cm)');
    plot(ax2, time_vector, sim_T4, 'm-', 'LineWidth', 2, 'DisplayName', 'Sim T4 (r=6cm)');
    plot(ax2, time_vector, sim_T5, 'c-', 'LineWidth', 2, 'DisplayName', 'Sim T5 (r=8cm)');
    
    % Plot experimental sensors (Scatter Dots)
    if ~isempty(t_exp)
        plot(ax2, t_exp, T_exp(:,1), 'ro', 'MarkerSize', 3, 'MarkerFaceColor', 'r', 'DisplayName', 'Exp T1');
        plot(ax2, t_exp, T_exp(:,2), 'go', 'MarkerSize', 3, 'MarkerFaceColor', 'g', 'DisplayName', 'Exp T2');
        plot(ax2, t_exp, T_exp(:,3), 'bo', 'MarkerSize', 3, 'MarkerFaceColor', 'b', 'DisplayName', 'Exp T3');
        plot(ax2, t_exp, T_exp(:,4), 'mo', 'MarkerSize', 3, 'MarkerFaceColor', 'm', 'DisplayName', 'Exp T4');
        plot(ax2, t_exp, T_exp(:,5), 'co', 'MarkerSize', 3, 'MarkerFaceColor', 'c', 'DisplayName', 'Exp T5');
    end
    
    title(ax2, 'Rigorous Simulation vs. Experimental Data');
    xlabel(ax2, 'Time (s)'); ylabel(ax2, 'Temperature (°C)');
    legend(ax2, 'Location', 'northwest');
    xlim(ax2, [0, t_max]);
    
    timeTracker = xline(ax2, 0, 'k', 'LineWidth', 2, 'HandleVisibility', 'off');
    
    playBtn = uibutton(fig, 'Position', [50 50 100 40], 'Text', 'Play', ...
        'ButtonPushedFcn', @(btn,event) playAnimation());
    
    timeSlider = uislider(fig, 'Position', [200 70 800 3], ...
        'Limits', [0, t_max], 'Value', 0, ...
        'ValueChangedFcn', @(sld,event) updatePlot(round(sld.Value)));
    
    timeLabel = uilabel(fig, 'Position', [550 30 200 22], ...
        'Text', 'Time: 0 sec', 'FontWeight', 'bold', 'FontSize', 14);
    
    isPlaying = false;
    min_temp = min(T_history, [], 'all') - 0.5;
    max_temp = max(T_history, [], 'all') + 0.5;
    
    updatePlot(0);
    
    %% 6. Core Visualization Functions
    function updatePlot(current_time)
        t_idx = current_time + 1; 
        T_frame = T_history(:, :, t_idx);
        
        cla(ax1);

        if max(T_frame(:)) == min(T_frame(:))
             % If temperature is uniform, just show a solid flat color instead of contours
             imagesc(ax1, [min(x)*100 max(x)*100], [min(y)*100 max(y)*100], T_frame);
        else
            [~, ~] = contourf(ax1, X*100, Y*100, T_frame, 40, 'LineColor', 'none');
        end
        clim(ax1, [min_temp, max_temp]);
        colorbar(ax1);
        
        hold(ax1, 'on');
        theta = linspace(0, 2*pi, 100);
        for r_c = [2, 4, 6, 8]
            plot(ax1, r_c*cos(theta), r_c*sin(theta), 'w--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
        end
        plot(ax1, 0, 0, 'w+', 'MarkerSize', 8, 'LineWidth', 1.5, 'HandleVisibility', 'off');
        hold(ax1, 'off');
        
        title(ax1, sprintf('Simulation Temp Contour (Max T: %.1f °C)', max(T_frame(:))));
        xlabel(ax1, 'X Position (cm)');
        ylabel(ax1, 'Y Position (cm)');
        axis(ax1, 'equal');
        
        timeLabel.Text = sprintf('Time: %d sec', current_time);
        timeTracker.Value = current_time;
    end

    function playAnimation()
        if isPlaying
            isPlaying = false;
            playBtn.Text = 'Play';
            return;
        end
        
        isPlaying = true;
        playBtn.Text = 'Pause';
        
        while isPlaying && timeSlider.Value < t_max
            new_time = timeSlider.Value + 2; 
            if new_time > t_max
                new_time = t_max;
                isPlaying = false;
                playBtn.Text = 'Play';
            end
            
            timeSlider.Value = new_time;
            updatePlot(new_time);
            pause(0.01); 
        end
        
        if timeSlider.Value >= t_max
            isPlaying = false;
            playBtn.Text = 'Reset & Play';
            if strcmp(playBtn.Text, 'Reset & Play') && ~isPlaying
                timeSlider.Value = 0;
            end
        end
    end
end