classdef ForwardModel
    %FORWARDMODEL Frequency-domain thermal forward model for a film on a substrate.
    %
    %   Computes the complex surface temperature response T0tilde(x,y) of a
    %   film/substrate stack to a periodically modulated heat source. The
    %   solution is evaluated in Fourier space (T0hat(u,v)) by an external
    %   solver and then transformed back to real space with an inverse FFT.
    %   If any inputs are DesignVariable objects, the Jacobian of the output
    %   with respect to the design variables is propagated alongside it.
    %
    %   Usage:
    %       fm = ForwardModel("iso", "iso", true);
    %       T0tilde = fm.solve(...);   % see solve() for the argument list
    %
    %   Dimension convention for outputs (and for reshaped inputs):
    %       dim 1,2 : x, y (space)
    %       dim 3   : batch over conductivity / thermophysical parameters
    %       dim 4   : batch over tensor orientation parameters
    %       dim 5   : modulation frequency
    %
    %   Depends on: IsotropyEnum, DesignVariable, newRootLen, interpolate,
    %               unif_infinite, unif_finite.

    properties
        film_2tensor_handle  % function handle: film conductivity/orientation -> tensor components (+ Jacobian)
        sub_2tensor_handle   % same, for the substrate
        T0hat_handle         % Fourier-space solver (@unif_infinite or @unif_finite)
    end

    methods
        function obj = ForwardModel(film_isotropy, sub_isotropy, inf_sub_thickness)
            %FORWARDMODEL Construct a model for the given film/substrate types.
            %   film_isotropy, sub_isotropy : IsotropyEnum values (e.g. "iso")
            %                                 selecting how conductivity is
            %                                 mapped to a conductivity tensor.
            %   inf_sub_thickness           : true  -> semi-infinite substrate
            %                                 false -> finite-thickness substrate
            %                                 (default true)
            arguments
                film_isotropy (1,1) IsotropyEnum
                sub_isotropy  (1,1) IsotropyEnum
                inf_sub_thickness (1,1) logical = true;
            end
            % Each enum supplies a function that turns its conductivity and
            % orientation parameters into tensor components, plus the
            % Jacobian of those components w.r.t. the parameters.
            obj.film_2tensor_handle = film_isotropy.toTensor;
            obj.sub_2tensor_handle = sub_isotropy.toTensor;

            % Choose the Fourier-space solver by substrate thickness
            if inf_sub_thickness
                obj.T0hat_handle = @unif_infinite;
            else
                obj.T0hat_handle = @unif_finite;
            end
        end

        function T0tilde = solve(obj, ...
                film_cond, film_orient, lnCf, lnaf, logitRf, lnhf, ...
                sub_cond,  sub_orient,  lnCs, lnas, logitRs, lnhs, ...
                lnRth, Sxx, Syy, Sxy, P, f, ifft_x_max, ifft_Nx, Xprobe ...
            )
            %SOLVE Surface temperature response in real space.
            %
            %   Film inputs:
            %     film_cond   cell array of conductivity parameters
            %     film_orient cell array of orientation parameters ({} if isotropic)
            %     lnCf        log volumetric heat capacity
            %     lnaf        log optical absorption coefficient (assumed)
            %     logitRf     logit of reflectivity (assumed)
            %     lnhf        log film thickness
            %   Substrate inputs (same meaning; lnhs may be [] when the
            %   substrate is semi-infinite):
            %     sub_cond, sub_orient, lnCs, lnas, logitRs, lnhs
            %   Interface / source inputs:
            %     lnRth       log film-substrate thermal boundary resistance
            %     Sxx,Syy,Sxy components of the heating spot's covariance matrix
            %     P           heating power
            %     f           modulation frequency(ies)
            %   FFT grid / output inputs:
            %     ifft_x_max  half-width of the real-space grid
            %     ifft_Nx     number of grid points per dimension
            %     Xprobe      optional [N x 2] list of [x y] points at which to
            %                 interpolate the result (if empty, the full grid
            %                 is returned)
            %
            %   Output T0tilde has size [Nx Ny N n Nf] on the full grid, or
            %   [Nprobe ... ] after interpolation (exact shape set by interpolate()).
            %   It is a DesignVariable if a Jacobian was computed.
            arguments
                obj (1,1) ForwardModel
                film_cond
                film_orient
                lnCf
                lnaf
                logitRf
                lnhf
                sub_cond
                sub_orient 
                lnCs 
                lnas 
                logitRs 
                lnhs 
                lnRth 
                Sxx 
                Syy 
                Sxy
                P 
                f 
                ifft_x_max 
                ifft_Nx 
                Xprobe = [];
            end

            %% ---- Reshape inputs so they broadcast along the right dimensions
            % Conductivity / material parameters -> dim 3
            for i = 1:numel(film_cond)
                film_cond{i} = reshape(film_cond{i}, 1, 1, []);
            end
            % Orientation parameters -> dim 4
            for i = 1:numel(film_orient)
                film_orient{i} = reshape(film_orient{i}, 1, 1, 1, []);
            end
            lnCf = reshape(lnCf, 1, 1, []);
            lnaf = reshape(lnaf, 1, 1, []);
            logitRf = reshape(logitRf, 1, 1, []);
            lnhf = reshape(lnhf, 1, 1, []);
            for i = 1:numel(sub_cond)
                sub_cond{i} = reshape(sub_cond{i}, 1, 1, []);
            end
            for i = 1:numel(sub_orient)
                sub_orient{i} = reshape(sub_orient{i}, 1, 1, 1, []);
            end
            lnCs = reshape(lnCs, 1, 1, []);
            lnas = reshape(lnas, 1, 1, []);
            logitRs = reshape(logitRs, 1, 1, []);
            lnhs = reshape(lnhs, 1, 1, []);
            lnRth = reshape(lnRth, 1, 1, []);
            % Frequency -> dim 5
            f = reshape(f, 1, 1, 1, 1, []);

            % The grid/probe inputs are plain numerics; their derivatives are not tracked
            if isa(ifft_x_max, "DesignVariable") || isa(ifft_Nx, "DesignVariable") || isa(Xprobe, "DesignVariable")
                error("ForwardModel does not currently support x_max, Nx, or Xprobe as DesignVariable objects")
            end
            
            %% ---- Build the real-space and Fourier-space grids
            % ifft_x_max may be a scalar or vary along dim 5 (one value per
            % frequency), in which case the grids below also vary along dim 5.
            dx = ifft_x_max ./ floor(ifft_Nx/2);       % real-space spacing
            du = 1 ./ (ifft_Nx * dx);                  % Fourier-space spacing (cycles per length)
            steps = -floor(ifft_Nx/2) : ceil(ifft_Nx/2) - 1;   % zero-centered index
            x = steps(:) .* dx;       % x varies down dim 1
            y = steps(:).' .* dx;     % y varies along dim 2
            u = steps(:) .* du;       % spatial frequency conjugate to x
            v = steps(:).' .* du;     % spatial frequency conjugate to y

            %% ---- Convert conductivities to tensors and assemble the chain-rule Jacobian
            % Design variables share one "root" parameter vector of length N1.
            % The tensor components are treated as extra intermediate
            % variables, giving an extended vector of length N2:
            %     [root params (N1); film tensor comps; substrate tensor comps]
            % Jac1 (N2 x N1) maps the root vector to this extended vector, so
            % d(output)/d(root) = d(output)/d(extended) * Jac1.
            Jac1 = [];
            [film_tensor, film_tensor_jac] = obj.film_2tensor_handle(film_cond{:}, film_orient{:});
            if ~isempty(film_tensor_jac)
                Jac1 = [eye(size(film_tensor_jac,2)); film_tensor_jac];
            end
            [sub_tensor, sub_tensor_jac] = obj.sub_2tensor_handle(sub_cond{:}, sub_orient{:});
            if ~isempty(sub_tensor_jac)
                if isempty(Jac1)
                    Jac1 = eye(size(sub_tensor_jac,2));
                end
                Jac1 = [Jac1; sub_tensor_jac];
            end

            %% ---- Solve for the temperature in Fourier space
            if isempty(Jac1)
                % No gradients requested: call the solver directly
                [T0hat, T0hat_jac] = obj.T0hat_handle( ...
                    film_tensor{:}, lnCf, lnaf, logitRf, lnhf, ...
                    sub_tensor{:},  lnCs, lnas, logitRs, lnhs, ...
                    lnRth, Sxx, Syy, Sxy, P, f, u, v ...
                );
            else
                [N2, N1] = size(Jac1);
                indx = N1;   % tensor components are numbered after the N1 root params

                % Wrap each tensor component as a DesignVariable with its own
                % slot in the extended vector (indices indx+1 ... next).
                if ~isempty(film_tensor_jac)
                    for i = 1:length(film_tensor)
                        next = indx+numel(film_tensor{i});
                        film_tensor{i} = DesignVariable(film_tensor{i}, reshape(indx+1:next, size(film_tensor{i})), N2);
                        indx = next;
                    end
                end
                if ~isempty(sub_tensor_jac)
                    for i = 1:length(sub_tensor)
                        next = indx+numel(sub_tensor{i});
                        sub_tensor{i} = DesignVariable(sub_tensor{i}, reshape(indx+1:next, size(sub_tensor{i})), N2);
                        indx = next;
                    end
                end

                % Remaining inputs: extend their Jacobians to the length-N2
                % extended vector (newRootLen) so every argument is consistent.
                % Order must match the solver's signature.
                args = [ ...
                    film_tensor(:)', ...
                    {newRootLen(lnCf, N2)}, ...
                    {newRootLen(lnaf, N2)}, ...
                    {newRootLen(logitRf, N2)}, ...
                    {newRootLen(lnhf, N2)}, ...
                    sub_tensor(:)', ...
                    {newRootLen(lnCs, N2)}, ...
                    {newRootLen(lnas, N2)}, ...
                    {newRootLen(logitRs, N2)}, ...
                    {newRootLen(lnhs, N2)}, ...
                    {newRootLen(lnRth, N2)}, ...
                    {newRootLen(Sxx, N2)}, ...
                    {newRootLen(Syy, N2)}, ...
                    {newRootLen(Sxy, N2)}, ...
                    {newRootLen(P, N2)}, ...
                    {newRootLen(f, N2)}, ...
                    {newRootLen(u, N2)}, ...
                    {newRootLen(v, N2)} ...
                ];

                [T0hat, T0hat_jac] = obj.T0hat_handle(args{:});
                % Chain rule: extended-vector Jacobian -> root-vector Jacobian
                T0hat_jac = T0hat_jac * Jac1;
            end

            %% ---- Inverse FFT back to real space
            [Nx,Ny,N,n,Nf] = size(T0hat);
            % Last dimension of the Jacobian = number of root parameters
            % (zero if no gradients were computed)
            T0hat_jac = reshape(full(T0hat_jac), Nx,Ny,N,n,Nf,[]);
            N1 = size(T0hat_jac, 6);

            % fftshift/ifftshift convert between the zero-centered grid and
            % the FFT's native ordering. Dividing by dx^2 scales the discrete
            % inverse transform to approximate the continuous one
            % (since du*dv*Nx*Ny = 1/dx^2).
            T0tilde = ifftshift(ifft2(fftshift(T0hat)))./dx./dx;
            T0tilde_jac = ifftshift(ifft2(fftshift(T0hat_jac)))./dx./dx;

            % Flatten to a [numel(T0tilde) x N1] Jacobian matrix
            Jac = reshape(T0tilde_jac, [], N1);
            
            % Attach the Jacobian so downstream code can differentiate
            if ~isempty(Jac)
                T0tilde = DesignVariable(T0tilde, [], size(Jac,2), Jac);
            end

            %% ---- Optionally sample at the requested probe points
            if ~isempty(Xprobe)
                T0tilde = interpolate(x, y, T0tilde, Xprobe, "spline");
            end
        end
    end
end
