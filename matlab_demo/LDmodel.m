classdef LDmodel
%{
    LDmodel : reimplementation of LDsol.model_solspace (matlab_processing/LDsol.m)

    Scope (Nov 2026 rebuild):
        model_solspace reproduces LDsol.model_solspace up to the selection of an
        arbitrary origin solution, followed by the *preliminaries* of
        verify_flow_transformation (LDsol.m lines ~759-1143, plus the global G/B SVDs
        that do not depend on the origin). The commuting-basis construction, the
        canonical coordinates and the flow transformation itself are left to be
        completed (see the "bag of tricks" marker in verify_flow_transformation).

    Changes relative to LDsol.model_solspace:
        - coordinate map: fmap_ may supply an affine map for every N1 base coordinate
          (x, u, ..., u^(N-1)); see LDmodel.fit_coordinate_map. If only (x,u) are
          supplied, the LDsol chain-consistent extension (no shift) is used.
        - single tall SVDs for R, G and B; the page-SVD variants are dropped. Row
          weighting of every stacked matrix is an explicit option ('none','row','obs');
          defaults reproduce LDsol (R raw, G/B/H rows unit length).
        - no per-observation LDsol/adlam objects are stored; the arrays needed
          downstream are stored directly, and J_tau_u, G and B are assembled in
          vectorised form.
        - removed: fspace_0, Hmat_0/H_0_svd, Hmat_RN1/H_RN1_svd, the paring of
          Gmat_N1_net (Gsvd_N1_net_full is what downstream uses), Mcom/Mnet/Ncom/Nnet
          bases, JJF/Gc page SVDs, JF_S_unit_tns, LamN_T_v1_ttns.
        - compute_trivial_Hermite_jet works in the scaled variable t = (x-xh)/h, which
          removes the ~h^(-(2N+3)) conditioning loss of the origin fit (the LDsol
          version is numerically rank deficient for N=2 at typical sample spacing).
        - compute_local_canonical_coordinates warns when the Jacobian of the chart is
          numerically rank deficient (previously silent truncation).
        - opts.bor_total_max (default NaN) : when set, the vector field library fspace_RN1
          is every monomial of net order <= bor_total_max in the N1 base coordinates
          (LDmodel.build_fspace_RN1), in place of the derivative order pare. With
          opts.bor_total_pare (default true) the library is then pared to a prefix of
          that set until G_net (R when N = 1) is overdetermined. adlam is always given
          the full requested Pmat; the observations are prolonged once and the arrays
          restricted to the prefix afterwards.
%}
    methods (Static)

        function opts_out = default_opts(dat_)
            opts_out = struct( ...
                'bor_max', 6, ...           % maximum polynomial order per coordinate
                'bor_total_max', NaN, ...   % if not NaN : vector field library = all monomials of net order <= value
                'bor_total_pare', true, ... % pare the total order library until G_net (R when N = 1) is overdetermined
                'wR', 'none', ...           % weighting of R (ratio condition) rows : 'none' | 'row' | 'obs'
                'wDprN', 'none', ...        % weighting of DprN rows stacked under R
                'wG', 'row', ...            % weighting of [G ; DprN] rows
                'wB', 'row', ...            % weighting of B_tau rows
                'wH', 'row', ...            % weighting of H_tvf and d2x lambda rows
                'diagnostic_svds', true, ...% also decompose matrices used only for diagnostics
                'verbose', true ...
            );
            if ((nargin==1) && isfield(dat_,'bor_max'))
                opts_out.bor_max = dat_.bor_max;
            end
            if ((nargin==1) && isfield(dat_,'bor_total_max'))
                opts_out.bor_total_max = dat_.bor_total_max;
            end
        end

        function fmap_out = fit_coordinate_map(Sobs_,ndep_,mode_)
            %{
                affine map of observed coordinates onto [-1,1].
                mode_ = 'N1' : independent map for every N1 base coordinate (x, u, ..., u^(N-1))
                mode_ = '0'  : map (x,u) only. model_solspace then extends it to the
                               derivative coordinates with chain consistent scaling and
                               no shift (LDsol behavior).
            %}
            if (nargin<3), mode_ = 'N1'; end
            Smat = cell2mat(Sobs_(:)');
            ndim = size(Smat,1);
            kor = (ndim-1)/ndep_ - 1;
            switch mode_
                case 'N1'
                    inds = 1:(1+ndep_*kor);
                otherwise
                    inds = 1:(1+ndep_);
            end
            [smin,smax] = bounds(Smat(inds,:),2);
            sdel = smax-smin;
            sdel(sdel==0) = 1;
            fmap_out = struct( ...
                'Omap_a', 2./sdel, ...
                'Omap_b', -(smax+smin)./sdel, ...
                'mode', mode_ ...
            );
        end

        function mod_out = model_solspace(Sobs_,dat_,fmap_,opts_)
            if (nargin<4)
                opts = LDmodel.default_opts(dat_);
            else
                opts = opts_;
            end
            Asvd_package = @(varargin) LDmodel.Asvd_package(varargin{:});
            wrows = @(A_,mode_,nrow_) LDmodel.weight_rows(A_,mode_,nrow_);
            vprint = @(varargin) LDmodel.vprint(opts.verbose,varargin{:});

            %% ---------------------------------------------------------------
            %   observations, N -> N1 reshuffle
            %  ---------------------------------------------------------------
            [ndep,nvar] = deal(dat_.ndep, dat_.ndep+1);
            [Smat,nobs,ncrv,kor,ndim,npts_per_crv,ipts_crv] = ldaux.unpack_Scell(Sobs_,ndep);
            xumat = Smat(1:nvar,:);
            xvec = xumat(1,:);
            uNtns = reshape( Smat(2:end,:) , ndep , kor+1 , nobs );
            uNm1mat = reshape( uNtns(:,1:(end-1),:), ndep*kor, nobs );
            dxuNtns = uNtns(:,2:end,:);
            dxumat = reshape( dxuNtns, ndep*kor, nobs );

            %% X | U0 | ... | UN --> X | U0 ... UNm1 | U1 ... UN
            xumat_N1 = [ xvec ; uNm1mat ];
            Smat_N1 = [ xumat_N1 ;  dxumat ];

            ndep_N1 = ndep*kor;
            nvar_N1 = 1+ndep_N1;
            ndim_N1 = 1 + 2*ndep_N1;
            iN1_2_N = [1:nvar_N1 (ndim_N1-ndep+1):ndim_N1];

            %% ---------------------------------------------------------------
            %   function spaces
            %  ---------------------------------------------------------------
            bor_max = opts.bor_max;
            bor_N1 = 1;
            [Plen_N1, Pmat_N1, ~] = ldaux.count_set_P_len(bor_N1,ndep_N1+1);
            while ((Plen_N1 < nobs) && (bor_N1 < bor_max))
                bor_N1 = bor_N1 + 1;
                [Plen_N1, Pmat_N1, ~] = ldaux.count_set_P_len(bor_N1,ndep_N1+1);
            end
            if (Plen_N1>=nobs)
                % pare down jet space model if fspace is too big for overdetermined H_N1 matrix
                if (kor==1)
                    bor_N1 = bor_N1 - 1;
                    [Plen_N1, Pmat_N1, ~] = ldaux.count_set_P_len(bor_N1,ndep_N1+1);
                else
                    % pare down by restricting polynomial order of derivative terms
                    ord_i = bor_N1;
                    Pmat_N1 = Pmat_N1(:, sum(Pmat_N1((nvar+1):end,:),1) <= ord_i );
                    while ((size(Pmat_N1,2) >= nobs)&&(ord_i > 1))
                        ord_i = ord_i-1;
                        Pmat_N1 = Pmat_N1(:, sum(Pmat_N1((nvar+1):end,:),1) <= ord_i );
                    end
                    Plen_N1 = size(Pmat_N1,2);
                end
            end

            % coordinate map of the N1 base space
            fmap_N1 = LDmodel.extend_coordinate_map(fmap_,ndep,kor);

            fspace_N1 = struct();
            fspace_N1.Omap_a = fmap_N1.Omap_a;
            fspace_N1.Omap_b = fmap_N1.Omap_b;
            fspace_N1.Omap_A = fspace_N1.Omap_a .* eye(length(fspace_N1.Omap_a));
            if (isfield(fmap_,'fam')), fspace_N1.fam = fmap_.fam; end
            fspace_N1.bor = bor_N1;
            fspace_N1.Plen = Plen_N1;
            fspace_N1.Pmat = Pmat_N1;
            fspace_N1.ntheta = (1+ndep_N1)*Plen_N1;
            fspace_N1 = adlam.init_fspace_family(fspace_N1);

            % vector field library : derivative order pare of the N1 library until G is overdetermined,
            % or every monomial of net order <= opts.bor_total_max (takes precedence when not NaN)
            [fspace_RN1,fspace_RN1_info] = LDmodel.build_fspace_RN1(fspace_N1,nobs,ndep,kor,opts);
            if (~fspace_RN1_info.R_net_overdetermined)
                vprint('(LDmodel::model_solspace) warning: R_net underdetermined (mrow=%d, ntheta=%d), get more points \n', ...
                    fspace_RN1_info.mrow_R_net, fspace_RN1.ntheta );
            end
            if ((kor>1) && (~fspace_RN1_info.G_net_overdetermined))
                vprint('(LDmodel::model_solspace) warning: G_net underdetermined (mrow=%d, ntheta=%d), get more points \n', ...
                    fspace_RN1_info.mrow_G_net, fspace_RN1.ntheta );
            end
            if (fspace_RN1_info.pared)
                vprint('(LDmodel::model_solspace) pared RN1 library to fit %d %s rows : %s, %d of %d monomials (C_RN1 %d -> %d) \n', ...
                    fspace_RN1_info.mrow_target, fspace_RN1_info.target, fspace_RN1_info.rule, ...
                    fspace_RN1_info.Plen, fspace_RN1_info.Plen_full, fspace_RN1_info.ntheta_full, fspace_RN1_info.ntheta);
            end
            Plen_RN1_full = fspace_RN1.Plen_full; % prolonged library (fspace_RN1.Pmat)
            Plen_RN1 = fspace_RN1.Plen; % kept prefix
            ntheta_RN1 = fspace_RN1.ntheta;
            inds_P_RN1 = fspace_RN1.inds;

            % lambda -> block diagonal Lambda rows, nvar_ x (Plen*nvar_)
            immerse_l_Lamspc = @(l_,nvar_) kron(eye(nvar_), reshape(l_,1,[]));

            %% ---------------------------------------------------------------
            %   prolongation of the observations : once, over the full RN1 library
            %  ---------------------------------------------------------------
            tic0 = tic;
            lvs_N1 = zeros(Plen_N1,nobs);
            Jltns_N1 = zeros(nvar_N1,Plen_N1,nobs);
            lvs_RN1 = zeros(Plen_RN1_full,nobs);
            Jltns_RN1 = zeros(nvar_N1,Plen_RN1_full,nobs);
            dxl_RN1 = zeros(Plen_RN1_full,nobs);
            lNx_RN1 = zeros(ndep_N1,Plen_RN1_full,nobs);
            Jdxl_N1_tns = zeros(ndim_N1,Plen_RN1_full,nobs);
            Jl1x_N1_ttns = zeros(ndep_N1,Plen_RN1_full,ndim_N1,nobs);
            Hmat_N1 = zeros(nobs,Plen_N1); % tvf derivative of the N1 function library
            for iobs = 1:nobs
                lN1_i = adlam( fspace_N1, xumat_N1(:,iobs) );
                lvs_N1(:,iobs) = (lN1_i.lrow_vals)';
                Jltns_N1(:,:,iobs) = lN1_i.Jl;
                Hmat_N1(iobs,:) = [ 1.0 , dxumat(:,iobs)' ]*lN1_i.Jl;

                lR_i = adlam( fspace_RN1, xumat_N1(:,iobs), dxumat(:,iobs) );
                lvs_RN1(:,iobs) = lR_i.lrow_vals(:);
                Jltns_RN1(:,:,iobs) = lR_i.Jl;
                dxl_RN1(:,iobs) = lR_i.dkxl(1,:)';
                lNx_RN1(:,:,iobs) = lR_i.lkx(:,:,1);
                Jdxl_N1_tns(:,:,iobs) = lR_i.Jdkxl(:,:,1);
                Jl1x_N1_ttns(:,:,:,iobs) = reshape(lR_i.Jlkx(:,:,1,:),[ndep_N1 Plen_RN1_full ndim_N1]);
            end

            %% restrict the prolonged library to the kept prefix
            if (Plen_RN1 < Plen_RN1_full)
                lvs_RN1 = lvs_RN1(inds_P_RN1,:);
                Jltns_RN1 = Jltns_RN1(:,inds_P_RN1,:);
                dxl_RN1 = dxl_RN1(inds_P_RN1,:);
                lNx_RN1 = lNx_RN1(:,inds_P_RN1,:);
                Jdxl_N1_tns = Jdxl_N1_tns(:,inds_P_RN1,:);
                Jl1x_N1_ttns = Jl1x_N1_ttns(:,inds_P_RN1,:,:);
            end

            %% encode prolonged vector fields, ratio and prolongation consistency conditions
            LamN_tns_RN1 = zeros(ndim_N1,ntheta_RN1,nobs); % prolonged vfield encoding, acts on theta
            Rtns_N1 = zeros(ndep_N1,ntheta_RN1,nobs); % ratio conditions, v_U - dU v_x = 0
            DprN_tns = zeros(ndep*(kor-1),ntheta_RN1,nobs); % prolongation consistency of recast variables
            for iobs = 1:nobs
                Lam_i = [ ...
                    immerse_l_Lamspc(lvs_RN1(:,iobs),nvar_N1) ; ...
                    [ -lNx_RN1(:,:,iobs) , immerse_l_Lamspc(dxl_RN1(:,iobs),ndep_N1) ] ...
                ];
                LamN_tns_RN1(:,:,iobs) = Lam_i;
                Rtns_N1(:,:,iobs) = Lam_i(2:nvar_N1,:) - dxumat(:,iobs)*Lam_i(1,:);
                for k = 2:kor
                    iiU = 1 + (k-1)*ndep + (1:ndep); % U block of u^(k-1)
                    iidU = nvar_N1 + (k-2)*ndep + (1:ndep); % dU block of d_x u^(k-2)
                    DprN_tns((k-2)*ndep + (1:ndep),:,iobs) = Lam_i(iidU,:) - Lam_i(iiU,:);
                end
            end
            toc1 = toc(tic0);
            vprint('(LDmodel::model_solspace) prolonged %d observations over Q=%d, N=%d (B=%d) jet space, O=%d (C_N1=%d, C_RN1=%d, RN1 %s), encoded %dx%d R in %.3f seconds \n', ...
                nobs, ndep, kor, ndim, fspace_N1.bor, fspace_N1.ntheta, ntheta_RN1, fspace_RN1_info.rule, ndep_N1*nobs, ntheta_RN1, toc1);

            stack_tns = @(T_) reshape(permute(T_,[2 1 3]), size(T_,2), [])'; % rows x cols x obs -> (rows*obs) x cols, obs major
            Rmat_N1 = stack_tns(Rtns_N1);
            DprN_mat = stack_tns(DprN_tns);
            % Plen x nvar_N1 x ndim_N1 x nobs, Lambda tensors (LDsol convention)
            LamN_T_ttns_RN1 = reshape(permute(LamN_tns_RN1,[2 1 3]),[Plen_RN1 nvar_N1 ndim_N1 nobs]);

            %% ---------------------------------------------------------------
            %   function library over S : invariants of the tvf
            %  ---------------------------------------------------------------
            Jl_N1_svd = Asvd_package( stack_tns(Jltns_N1) );
            Jl_N1_svd.YJl = Jl_N1_svd.V(:,1:(Jl_N1_svd.r));
            Jl_N1_svd.H_YJl_svd = Asvd_package( wrows(Hmat_N1*Jl_N1_svd.YJl,opts.wH,1) );

            %% ---------------------------------------------------------------
            %   R matrix and the trivial vector field over S
            %  ---------------------------------------------------------------
            tic0 = tic;
            Rmat_N1_w = wrows(Rmat_N1,opts.wR,ndep_N1);
            if (kor>1)
                Rmat_N1_net = [ Rmat_N1_w ; wrows(DprN_mat,opts.wDprN,ndep*(kor-1)) ];
            else
                Rmat_N1_net = Rmat_N1_w;
            end
            Rsvd_N1_net = Asvd_package(Rmat_N1_net);
            nsvd = 1;
            if (opts.diagnostic_svds)
                Rsvd_N1 = Asvd_package(Rmat_N1_w);
                if (kor>1)
                    DprN_svd = Asvd_package(wrows(DprN_mat,'row',1));
                else
                    DprN_svd = [];
                end
                nsvd = nsvd + 1 + (kor>1);
            else
                [Rsvd_N1,DprN_svd] = deal([]);
            end
            toc1 = toc(tic0);
            vprint('(LDmodel::model_solspace) decomposed %d R + DprN matrices in %.2f seconds: R_net %dx%d (r=%d,k=%d) \n', ...
                nsvd, toc1, size(Rmat_N1_net,1), size(Rmat_N1_net,2), Rsvd_N1_net.r, Rsvd_N1_net.dim-Rsvd_N1_net.r);

            vth_RN1_net = LDmodel.comp_LDTVF(Rsvd_N1_net.W, lvs_RN1); % ntheta by nobs
            [tau_uN_RN1_net,J_tau_u_RN1] = LDmodel.comp_tau_J_S(vth_RN1_net, ...
                lvs_RN1, dxl_RN1, lNx_RN1, Jltns_RN1, Jdxl_N1_tns, Jl1x_N1_ttns);
            tauN1_S_mat = [ ones(1, nobs) ; reshape(tau_uN_RN1_net,ndim_N1-1,nobs) ];
            uNp1_tvf_mat = reshape(cat(1, tau_uN_RN1_net(:,1,:), tau_uN_RN1_net((end-ndep+1):end,2,:)),ndim-1,nobs);
            tauN_S_mat = [ ones(1, nobs) ; uNp1_tvf_mat ];

            tau_u_RN1_net = reshape(tau_uN_RN1_net(:,1,:),ndep,kor,[]);
            err_tau_u_RN1_net = tau_u_RN1_net-dxuNtns;
            if (opts.verbose)
                LDmodel.err_stats('tau_u_RN1_net', abs(err_tau_u_RN1_net./dxuNtns), ndep, kor);
            end

            %% ---------------------------------------------------------------
            %   G and B matrices
            %  ---------------------------------------------------------------
            tic0 = tic;
            Plen_GN1 = Plen_RN1;
            ntheta_GN1 = ntheta_RN1;
            JF_N1 = cat(2, J_tau_u_RN1((end-ndep+1):end,1:nvar_N1,1,:), -eye(ndep).*ones(1,1,1,nobs));
            JF_N1 = reshape(JF_N1,ndep,ndim,nobs);
            % induced infinitesimal criterion
            Gtns_N1 = pagemtimes(JF_N1, LamN_tns_RN1(iN1_2_N,:,:));
            % commutativity with the trivial vector field, base and recast derivative components
            J1_tns = reshape(J_tau_u_RN1(:,1:nvar_N1,1,:),[ndep_N1 nvar_N1 nobs]);
            J2_tns = reshape(J_tau_u_RN1(:,:,2,:),[ndep_N1 ndim_N1 nobs]);
            tN1_tns = reshape(tauN1_S_mat,[ndim_N1 1 nobs]);
            d2xl_N1_tns = pagemtimes(tN1_tns,'transpose',Jdxl_N1_tns,'none'); % 1 x Plen x nobs, d^2_x lambda
            tau_lkx_tns = reshape(sum(Jl1x_N1_ttns .* reshape(tauN1_S_mat,[1 1 ndim_N1 nobs]),3),[ndep_N1 Plen_RN1 nobs]);
            Btns_t0_N1 = zeros(nvar_N1,ntheta_GN1,nobs);
            Btns_tdxu_N1 = zeros(ndep_N1,ntheta_GN1,nobs);
            for iobs = 1:nobs
                Btns_t0_N1(:,:,iobs) = immerse_l_Lamspc(dxl_RN1(:,iobs),nvar_N1) ...
                    - [ zeros(1,nvar_N1) ; J1_tns(:,:,iobs) ] * LamN_tns_RN1(1:nvar_N1,:,iobs);
                Btns_tdxu_N1(:,:,iobs) = [ -tau_lkx_tns(:,:,iobs) , immerse_l_Lamspc(d2xl_N1_tns(1,:,iobs),ndep_N1) ] ...
                    - J2_tns(:,:,iobs) * LamN_tns_RN1(:,:,iobs);
            end
            d2xl_N1_mat = reshape(d2xl_N1_tns,Plen_RN1,nobs)';
            toc1 = toc(tic0);
            vprint('(LDmodel::model_solspace) encoded G (%dx%dx%d) and B_tau in %.2f seconds \n', ...
                size(Gtns_N1,1), size(Gtns_N1,2), size(Gtns_N1,3), toc1);

            tic0 = tic;
            Gmat_N1 = stack_tns(Gtns_N1);
            Bmat_t0_N1 = stack_tns(Btns_t0_N1);
            Bmat_tdxu_N1 = stack_tns(Btns_tdxu_N1);
            if (kor>1)
                Gmat_N1_net_full = [ Gmat_N1 ; DprN_mat ];
            else
                Gmat_N1_net_full = Gmat_N1;
            end
            if (size(Gmat_N1_net_full,1) <= size(Gmat_N1_net_full,2))
                vprint('(LDmodel::model_solspace) warning: G_net underdetermined (%dx%d) \n', size(Gmat_N1_net_full));
            end
            Gsvd_N1_net_full = Asvd_package(wrows(Gmat_N1_net_full,opts.wG,1));
            Bsvd_tN_N1 = Asvd_package(wrows([ Bmat_t0_N1 ; Bmat_tdxu_N1 ],opts.wB,1));
            d2xl_N1_svd = Asvd_package(wrows(d2xl_N1_mat,opts.wH,1));
            nsvd = 3;
            if (opts.diagnostic_svds)
                Gsvd_N1 = Asvd_package(wrows(Gmat_N1,opts.wG,1));
                Bsvd_t0_N1 = Asvd_package(wrows(Bmat_t0_N1,opts.wB,1));
                Bsvd_tdxu_N1 = Asvd_package(wrows(Bmat_tdxu_N1,opts.wB,1));

                % JF_pge_svd = LDmodel.A_page_svd_package( ...
                % cat(1, ...
                %     [zeros(ndep_N1-ndep,nvar) eye(ndep_N1-ndep) -eye(ndep_N1-ndep) zeros(ndep_N1-ndep,ndep)].*ones(1,1,nobs), ...
                %     cat(2, ...
                %         reshape(J_tau_u_RN1((end-ndep+1):end,1:nvar,1,:),ndep,nvar,nobs) , ...
                %         0.5*reshape(J_tau_u_RN1((end-ndep+1):end,(nvar+1):nvar_N1,1,:),ndep,ndep_N1-ndep,nobs) , ...
                %         0.5*reshape(J_tau_u_RN1((end-ndep+1):end,(nvar+1):nvar_N1,1,:),ndep,ndep_N1-ndep,nobs) , ...
                %         -eye(ndep).*ones(1,1,nobs) ...
                % )));

                inds_O0 = logical(reshape((sum(Pmat_GN1_full,1) == 0)' .* ones(1,nvar_N1), [],1));
                % inds_O0
                % keyboard
                Gc_O0_pge_svd = LDmodel.A_page_svd_package(Gc_tns(:,inds_O0,:));
                Gc_tns = cat(1, ...
                    Btns_t0_N1, ...
                    Btns_tdxu_N1, ...
                    reshape([d2xl_N1_mat , zeros(nobs,ntheta_GN1-Plen_GN1)]',1,ntheta_GN1,nobs), ...
                    Gtns_N1, ...
                    permute(reshape(DprN_T_ttns,ntheta_GN1,ndep*(kor-1),nobs),[2 1 3]) ...
                );

                nsvd = nsvd + 3;
            else
                [Gsvd_N1,Bsvd_t0_N1,Bsvd_tdxu_N1,JF_pge_svd] = deal([]);
            end
            % refine the trivial vector field model by intersecting R matrix kernal with G matrix kernal
            RGsvd_N1_net = Asvd_package([ Rmat_N1_net ; wrows(Gmat_N1,opts.wG,1) ]);
            W_R_sO = RGsvd_N1_net.W;
            nsvd = nsvd + 1;
            toc1 = toc(tic0);
            vprint('(LDmodel::model_solspace) decomposed %d G/B/RG matrices in %.2f seconds: G_net %dx%d (r=%d,k=%d), B_tau (r=%d,k=%d), RG (r=%d,k=%d) \n', ...
                nsvd, toc1, size(Gmat_N1_net_full,1), size(Gmat_N1_net_full,2), ...
                Gsvd_N1_net_full.r, Gsvd_N1_net_full.dim-Gsvd_N1_net_full.r, ...
                Bsvd_tN_N1.r, Bsvd_tN_N1.dim-Bsvd_tN_N1.r, RGsvd_N1_net.r, RGsvd_N1_net.dim-RGsvd_N1_net.r);

            %% ---------------------------------------------------------------
            %   global preliminaries of the flow transformation (origin independent)
            %  ---------------------------------------------------------------
            iPv_glb = inds_P_RN1;
            Plen_v = length(iPv_glb);
            ntheta_v = nvar_N1*Plen_v;

            tauN_S_unit_mat = tauN_S_mat ./ sqrt( sum(tauN_S_mat.^2,1) );
            tauN1_S_unit_mat = tauN1_S_mat ./ sqrt( sum(tauN1_S_mat.^2,1) );
            function Vtns_out = Proj_tN1_S(Vtns_in_)
                % ndim_N1 x ntheta x nobs, sample of tangent bundle stripped of comp. in the direction of tvf
                Vtns_out = Vtns_in_ - pagemtimes( reshape(tauN1_S_unit_mat,[ndim_N1 1 nobs]) , ...
                                pagemtimes(reshape(tauN1_S_unit_mat,[1 ndim_N1 nobs]) , Vtns_in_));
            end
            nDprN = ndep_N1-ndep; % = Q(N-1)
            % (LDsol used zeros(nDprN,1+nDprN) / zeros(nDprN) for the outer blocks, which is only
            %  the right width when N = 2; the general widths are nvar and ndep)
            UUT_DprN1 = 0.5*[ ...
                        zeros(nvar,ndim_N1) ;
                [ zeros(nDprN,nvar) , eye(nDprN), -eye(nDprN) , zeros(nDprN,ndep) ] ;
                [ zeros(nDprN,nvar) , -eye(nDprN), eye(nDprN) , zeros(nDprN,ndep) ] ;
                        zeros(ndep,ndim_N1) ;
            ];
            P_DprN1 = eye(ndim_N1) - UUT_DprN1;
            if (kor>1)
                jdxu_PDprN_JF = 0.5*reshape(sum(JF_N1(:,(nvar+1):nvar_N1,:),1),nDprN,nobs);
                jdxu_PDprN_JF = [ jdxu_PDprN_JF ; jdxu_PDprN_JF ]; % interior blocks of N1 Jacobian with DprN projected away from it
            else
                jdxu_PDprN_JF = zeros(0,nobs);
            end
            % ndim_N1 x nobs, each col is ( 1^T * PDprN JF )^T, perpendicular to orthogonal DprN rows
            j_PDprN_JF_N1_S = [  ...
                    reshape(sum(JF_N1(:,1:nvar,:),1),nvar,nobs);
                    jdxu_PDprN_JF;
                    reshape(sum(JF_N1(:,(end-ndep+1):end,:),1),ndep,nobs);
            ];
            j_PDprN_JF_N1_S_unit = j_PDprN_JF_N1_S ./ sqrt(sum(j_PDprN_JF_N1_S.^2,1));
            function Vtns_out = Proj_JFN1_S(Vtns_in_)
                % strip comp. in the direction of avg Jacobian, then comp. failing prolongation constraints
                Vtns_out = Vtns_in_ - pagemtimes( reshape(j_PDprN_JF_N1_S_unit,[ndim_N1 1 nobs]) , ...
                                    pagemtimes(reshape(j_PDprN_JF_N1_S_unit,[1 ndim_N1 nobs]) , Vtns_in_) );
                if (kor>1)
                    Vtns_out = pagemtimes(P_DprN1,Vtns_out);
                end
            end
            lvs_v0_mat = lvs_RN1(iPv_glb,:); % Plen x nobs
            Jl_v0_tns = permute(Jltns_RN1(:,iPv_glb,:),[2 1 3]); % Plen x nvar_N1 x nobs
            dxl_vdxu_mat = dxl_RN1(iPv_glb,:); % Plen x nobs
            Jdxl_vN_tns = permute( Jdxl_N1_tns(:,iPv_glb,:) , [2 1 3] ); % Plen x ndim_N1 x nobs
            l1x_vdxu_tns = lNx_RN1(:,iPv_glb,:); % ndep_N1 x Plen x nobs
            Jl1x_vN_ttns = Jl1x_N1_ttns(:,iPv_glb,:,:); % ndep_N1 x Plen x ndim_N1 x nobs
            LamN_T_vN_ttns = LamN_T_ttns_RN1(iPv_glb,:,:,:); % Plen x nvar_N1 x ndim_N1 x nobs
            LamN_T_v0_ttns = LamN_T_vN_ttns(:,:,1:nvar_N1,:); % Plen x nvar_N1 x nvar_N1 x nobs
            % ndim_N1 x nobs, prolonged vfield over S given Plen x nvar_N1 parameter matrix
            compute_vTh_S = @(thvmat_) [ ...
                thvmat_' * lvs_v0_mat ;
                thvmat_(:,2:end)' * dxl_vdxu_mat ...
                - reshape(pagemtimes(l1x_vdxu_tns, thvmat_(:,1)), [ndep_N1 nobs] ) ;
            ];
            % ndim x nobs, same but restricted to the N'th jet space
            compute_vNTh_S = @(thvmat_) [ ...
                thvmat_' * lvs_v0_mat ;
                thvmat_(:,(end-ndep+1):end)' * dxl_vdxu_mat ...
                - reshape(pagemtimes(l1x_vdxu_tns((end-ndep+1):end,:,:), thvmat_(:,1)), [ndep nobs] ) ;
            ];
            % ndim_N1 x C x nobs tensor of candidate vector fields, cols corresponding with W_ cols
            comp_W_image = @(W_) permute(pagemtimes(W_',reshape(LamN_T_vN_ttns,[size(W_,2) ndim_N1 nobs])), [2 1 3]);
            vtns2mat = @(v_) reshape(permute( v_,[2 1 3]), size(v_,2), ndim_N1*nobs )';

            % vector field coefficient library over S
            Jlv_S_svd = Asvd_package(reshape(Jl_v0_tns,[Plen_v,nvar_N1*nobs])');
            Jdxlv_S_svd = Asvd_package(reshape(Jdxl_vN_tns,[Plen_v,ndim_N1*nobs])');
            Jl1v_S_svd = Asvd_package([ Jlv_S_svd.D' ; Jdxlv_S_svd.D' ]);
            % larger smooth function library for invariants
            D_Jlf_S = Jl_N1_svd.V(:,1:Jl_N1_svd.r);

            % G, B_tau and d2x lambda combinations (LDsol.m ~1150-1199, origin independent)
            Bt_svd = Bsvd_tN_N1;
            d2xl_v_svd = d2xl_N1_svd;
            Gn_svd = Gsvd_N1_net_full;
            pad_x = @(D_) [ D_ , zeros(size(D_,1),ntheta_v-Plen_v) ]; % act on theta_x only
            Bt2_svd = Asvd_package([ ...
                Bt_svd.D' ;
                pad_x(d2xl_v_svd.D') ;
            ]); % technically redundant, but improves conditioning
            % nullspace of Gc consists of vector fields that commute with tvf
            Gc_svd = Asvd_package([ ...
                Gn_svd.D' / Gn_svd.s(1) ;
                Bt2_svd.D' / Bt2_svd.s(1) ;
            ]);
            Gn2_svd = Asvd_package([ ...
                Gn_svd.D' / Gn_svd.s(1) ;
                pad_x(d2xl_v_svd.D' / d2xl_v_svd.s(1)) ;
            ]);

            %% ---------------------------------------------------------------
            %   choose an arbitrary origin for the generation of an intrinsic coordinate system
            %  ---------------------------------------------------------------
            [icrv_sO,i_sO_0,i_sO_1] = deal(1,1,2);
            if ( isfield(dat_,'icrv_sO') ), icrv_sO = dat_.icrv_sO; end
            if ( isfield(dat_,'i_sO_0') ), i_sO_0 = dat_.i_sO_0; end
            if ( isfield(dat_,'i_sO_1') ), i_sO_1 = dat_.i_sO_1; end
            ii_sO_0 = ipts_crv(1,icrv_sO) + (i_sO_0-1);
            ii_sO_1 = ipts_crv(1,icrv_sO) + (i_sO_1-1);
            jt_O = LDmodel.compute_trivial_Hermite_jet( ...
                [Smat(:,ii_sO_0) ; tau_uN_RN1_net((end-ndep+1):end,2,ii_sO_0)], ...
                [Smat(:,ii_sO_1) ; tau_uN_RN1_net((end-ndep+1):end,2,ii_sO_1)], ...
                ndep ...
            );
            s_O0 = [ jt_O.xh ; reshape( jt_O.Amat(1:kor,:)', ndep*(kor), 1 ) ]; % fitted base space origin, s_O0
            lamN1_sO = adlam( fspace_N1, s_O0 );

            % pass s_O0 to tvf model, get s_N, N+1'th derivative, and Jacobian at the origin
            [sol_O,f_O0,dxf_O0,vth_sO,lamRN1_sO,Jtu_sO,JtuN_sO] = LDmodel.initialize_origin( ...
                s_O0, fspace_RN1, W_R_sO, inds_P_RN1, ndep ...
            );
            sol_O.lamN1 = lamN1_sO;
            sol_O.lamRN1 = lamRN1_sO;

            s_O = [ s_O0 ; f_O0((end-ndep+1):end) ]; % jet space origin is the graph of tvf on s_O0
            sNp1_O = [ s_O ; dxf_O0((end-ndep+1):end) ];
            t_O = [ 1 ; sNp1_O((nvar+1):end) ]; % tvf tangent vector in the N'th jet space at the origin

            % P x kappa+1, non globally constant function parameters w gradient orthogonal to tvf
            Jl_N1_svd.YJlW_Eta_tvf = Jl_N1_svd.YJl * Jl_N1_svd.H_YJl_svd.W;
            % svd of the candidate canonical independent coordinate variable gradients at origin
            Jl_N1_svd.gEta_tvf_YJl_sO_svd = Asvd_package(lamN1_sO.Jl * Jl_N1_svd.YJlW_Eta_tvf );
            % P x nvar, parameters of canonical independent coordinates with orthogonal gradients at the origin
            Jl_N1_svd.Theta_Eta_tvf = Jl_N1_svd.YJlW_Eta_tvf * Jl_N1_svd.gEta_tvf_YJl_sO_svd.V( :, 1:(nvar_N1-1) );
            % 1 x (nvar-1), image of tvf independent coordinates over sO
            Jl_N1_svd.Eta_tvf_sO = lamN1_sO.lrow_vals * Jl_N1_svd.Theta_Eta_tvf;
            % nobs x (nvar-1), image of tvf independent coordinates over S
            Jl_N1_svd.Eta_tvf_S = lvs_N1' * Jl_N1_svd.Theta_Eta_tvf;

            %% ---------------------------------------------------------------
            %   flow transformation : local preliminaries at the origin
            %  ---------------------------------------------------------------
            flow_pckg = verify_flow_transformation(sol_O);

            function flow_out = verify_flow_transformation(solO_)
                iPv_ = solO_.iPv;
                tO_ = solO_.tN;
                JtuN_sO_ = solO_.JtuN;
                lamv_sO_ = solO_.lam_v;
                lamf_sO_ = solO_.lamN1;

                lv_b_sO = lamv_sO_.lrow_vals(iPv_);
                dxl_b_sO = lamv_sO_.dkxl(1,iPv_);
                l1x_b_sO = lamv_sO_.lkx(:,iPv_,1);
                Jlv_b_sO = lamv_sO_.Jl(:,iPv_);
                Jdxlv_b_sO = lamv_sO_.Jdkxl(:,iPv_,1);
                Jl1xv_b_sO = reshape(lamv_sO_.Jlkx(:,iPv_,1,:),[ndep_N1 Plen_v ndim_N1]);

                % nvar x C matrix, columns span tangent space of S0 at s0O
                V0spc_image = @(thtns_) reshape( ...
                    pagemtimes( thtns_, lv_b_sO(:) ) , [nvar_N1 size(thtns_,3)] );
                % ndep x C matrix, columns are vfield coeffs of dNxu in jet space
                VdNxuspc_image = @(thmat_,thtns_) ...
                    reshape( pagemtimes( thtns_((end-ndep+1):end,:,:) , dxl_b_sO(:) ) , [ndep size(thtns_,3)] ) ...
                    - l1x_b_sO((end-ndep+1):end,:,1) * thmat_(1:Plen_v,:) ;
                % ndep_N1 x C matrix, columns are vfield coeffs of dU in N1 jet space
                VdN1xuspc_image = @(thmat_,thtns_) ...
                    reshape( pagemtimes( thtns_(2:end,:,:) , dxl_b_sO(:) ) , [ndep_N1 size(thtns_,3)] ) ...
                    - l1x_b_sO(:,:,1) * thmat_(1:Plen_v,:) ;
                VNspc_image = @(thmat_,thtns_) [ V0spc_image(thtns_) ; VdNxuspc_image(thmat_,thtns_) ];
                VN1spc_image = @(thmat_,thtns_) [ V0spc_image(thtns_) ; VdN1xuspc_image(thmat_,thtns_) ];
                % thtns_ is nvar x Plen x C, pages are coordinate vfield parameter matrices, act on lambda vectors
                compute_sO_Tspc_image = @(thmat_) VNspc_image( ...
                    thmat_ , permute(reshape(thmat_,Plen_v,nvar_N1,size(thmat_,2)),[2 1 3]) );
                compute_sO_N1_Tspc_image = @(thmat_) VN1spc_image( ...
                    thmat_ , permute(reshape(thmat_,Plen_v,nvar_N1,size(thmat_,2)),[2 1 3]) );

                %% local computations at the origin
                tN_O_unit = tO_ / norm(tO_);
                tuN1_O_mat = [ tO_(1+(1:ndep_N1)) ; tO_((end-ndep_N1+1):end) ];
                tN1_O = [ 1 ; tuN1_O_mat(:) ];
                tN1_O_unit = tN1_O / norm(tN1_O);
                Jt0_sO = [ zeros(1,ndim) ; [ JtuN_sO_(:,1:nvar_N1,1) , zeros((nvar_N1-1),ndep) ] ]; % nvar_N1 x ndim
                Jf_sO = Jt0_sO( (end-ndep+1):end,1:nvar_N1 ); % ndep x nvar_N1, grad of N'th derivatives at sO
                JF_sO = [ Jf_sO , -eye(ndep) ]; % ndep x ndim, JF = ( Jf , -I )
                [JF_sO_svd,U_JF_sO] = Asvd_package(JF_sO');
                JF_sO_svd.U = U_JF_sO;
                P_JF_sO = eye(ndim) - U_JF_sO*U_JF_sO';
                % DprN condition baked in, alongside infinitesimal criterion
                JF_N1_sO = [ ...
                    [ Jf_sO zeros(ndep,ndep_N1-ndep) -eye(ndep)] ; ...
                    [ zeros(ndep_N1-ndep,nvar) eye(ndep_N1-ndep) -eye(ndep_N1-ndep) zeros(ndep_N1-ndep,ndep) ] ...
                ];
                [JF_N1_sO_svd, U_JF_N1_sO] = Asvd_package(JF_N1_sO');
                JF_N1_sO_svd.U = U_JF_N1_sO;
                P_JF_N1_sO = eye(ndim_N1) - U_JF_N1_sO*U_JF_N1_sO';

                LamN1_v_mat_sO = [ ...
                    immerse_l_Lamspc(lv_b_sO,nvar_N1) ; ...
                    [ -l1x_b_sO , immerse_l_Lamspc(dxl_b_sO,ndep_N1) ] ...
                ];
                G_N1_sO = JF_N1_sO*LamN1_v_mat_sO;
                Bmat_t0_sO = ...
                    immerse_l_Lamspc(dxl_b_sO,nvar_N1) ...
                    - [ zeros(1,nvar_N1) ;
                        JtuN_sO_(:,1:nvar_N1,1) ] * LamN1_v_mat_sO(1:nvar_N1,:);
                Bmat_tdxu_sO = ...
                [ -reshape(sum(Jl1xv_b_sO .* reshape(tN1_O,[1 1 ndim_N1]),3),[ndep_N1 Plen_v]) , ...
                  immerse_l_Lamspc(tN1_O'*Jdxlv_b_sO,ndep_N1) ] ...
                - (JtuN_sO_(:,:,2) * LamN1_v_mat_sO ) ;
                B_tN1_sO = [Bmat_t0_sO ; Bmat_tdxu_sO];
                DprN_mat_sO = zeros(ndep*(kor-1),ntheta_v);
                for k_ = 2:kor
                    iiU_ = 1 + (k_-1)*ndep + (1:ndep);
                    iidU_ = nvar_N1 + (k_-2)*ndep + (1:ndep);
                    DprN_mat_sO((k_-2)*ndep + (1:ndep),:) = LamN1_v_mat_sO(iidU_,:) - LamN1_v_mat_sO(iiU_,:);
                end

                %% helper functions (definitions only; used by the bag of tricks)
                function [vN_sO_vec,vN1_sO_vec,vN_S_mat,Btns_v0,Btns_vdxu,Bmat_vN1_sO] = compute_vth_sO_S_data(th_)
                    Th_v_mat = reshape(th_,[Plen_v nvar_N1]);
                    vN1_sO_vec = [  Th_v_mat' * lv_b_sO(:) ;
                                    Th_v_mat(:,2:end)' * dxl_b_sO(:) - l1x_b_sO*Th_v_mat(:,1) ];
                    vN_sO_vec = [vN1_sO_vec(1:nvar_N1) ; vN1_sO_vec((end-ndep+1):end) ];
                    v_S_mat = compute_vTh_S(Th_v_mat);
                    vN_S_mat = v_S_mat([1:nvar_N1 (ndim_N1-ndep+1):ndim_N1],:);
                    v_S_tns = reshape(v_S_mat,[ndim_N1 1 nobs]);

                    de_l_sO_vec = vN1_sO_vec(1:nvar_N1)' * Jlv_b_sO; % v^(0) ( lambda ) at sO
                    de_l_mat = reshape(pagemtimes(Jl_v0_tns,v_S_tns(1:nvar_N1,1,:)),[Plen_v nobs]); % over S
                    de_Lam_0_sO_tns = zeros(Plen_v,nvar_N1,nvar_N1);
                    de_Lam_0_ttns = zeros(Plen_v,nvar_N1,nvar_N1,nobs);
                    for ivar = 1:nvar_N1
                        de_Lam_0_sO_tns(:,ivar,ivar) = de_l_sO_vec';
                        de_Lam_0_ttns(:,ivar,ivar,:) = de_l_mat;
                    end
                    de_dxl_sO_vec = vN1_sO_vec' * Jdxlv_b_sO; % v^(1) ( dx lambda ) at sO
                    de_dxl_mat = reshape(pagemtimes(Jdxl_vN_tns,v_S_tns),[Plen_v nobs]); % over S
                    de_Lam_dxu_sO_tns = zeros(Plen_v,nvar_N1,ndep_N1);
                    de_Lam_dxu_ttns = zeros(Plen_v,nvar_N1,ndep_N1,nobs);
                    for idep = 1:ndep_N1
                        de_Lam_dxu_sO_tns(:,1,idep) = -reshape(Jl1xv_b_sO(idep,:,:),[Plen_v ndim_N1])*vN1_sO_vec;
                        de_Lam_dxu_sO_tns(:,idep+1,idep) = de_dxl_sO_vec';
                        de_Lam_dxu_ttns(:,1,idep,:) = -pagemtimes( ...
                            reshape(Jl1x_vN_ttns(idep,:,:,:), [Plen_v ndim_N1 nobs]), v_S_tns );
                        de_Lam_dxu_ttns(:,idep+1,idep,:) = de_dxl_mat;
                    end

                    Jv_0_sO_mat = Th_v_mat' * Jlv_b_sO' ; % nvar_N1 x nvar_N1, J ( v^(0) )
                    Jv_dxu_sO_mat = Th_v_mat(:,2:end)' * Jdxlv_b_sO' ...
                                    - reshape(pagemtimes(Jl1xv_b_sO , Th_v_mat(:,1)),[ndep_N1,ndim_N1]); % J ( v_dxu )
                    Jv_0_S_tns = pagemtimes( Th_v_mat' , Jl_v0_tns );
                    Jv_dxu_S_tns = pagemtimes( Th_v_mat(:,2:end)', Jdxl_vN_tns ) ...
                                    - reshape(sum(Th_v_mat(:,1).*permute(Jl1x_vN_ttns,[2 1 3 4]), 1),[ndep_N1 ndim_N1 nobs]);

                    Bmat_v0_sO = reshape(de_Lam_0_sO_tns,[ntheta_v nvar_N1])' - Jv_0_sO_mat * LamN1_v_mat_sO(1:nvar_N1,:);
                    Bmat_vdxu_sO = reshape(de_Lam_dxu_sO_tns,[ntheta_v ndep_N1])' - Jv_dxu_sO_mat * LamN1_v_mat_sO;
                    Bmat_vN1_sO = [Bmat_v0_sO ; Bmat_vdxu_sO];
                    Btns_v0 =  ...
                        permute(reshape(de_Lam_0_ttns,[ntheta_v nvar_N1 nobs]),[2 1 3]) ...
                        -pagemtimes(Jv_0_S_tns,permute(reshape(LamN_T_v0_ttns,[ntheta_v nvar_N1 nobs]),[2 1 3]));
                    Btns_vdxu = ...
                        permute(reshape(de_Lam_dxu_ttns,[ntheta_v ndep_N1 nobs]),[2 1 3]) ...
                        -pagemtimes(Jv_dxu_S_tns,permute(reshape(LamN_T_vN_ttns,[ntheta_v ndim_N1 nobs]),[2 1 3]));
                end
                function [Vspc_Th_i,VNspc_Th_i0,VN1spc_Th_i0] = compute_transversal_Tspace(Th_,VNi_unit_sO_)
                    VN1spc_Th_i0 = compute_sO_N1_Tspc_image(Th_);
                    VNspc_Th_i0 = [ VN1spc_Th_i0(1:nvar_N1,:) ; VN1spc_Th_i0((end-ndep+1):end,:) ];
                    Vspc_Th_i = VN1spc_Th_i0;
                    for ibse = 1:size(VNi_unit_sO_,2) % Gramm-Schmidtt away given basis unit tangent vectors
                        Vspc_Th_i = Vspc_Th_i - VNi_unit_sO_(:,ibse) * ( VNi_unit_sO_(:,ibse)' * Vspc_Th_i );
                    end
                    Vspc_Th_i = P_JF_N1_sO*Vspc_Th_i; % project away Jacobian components
                end
                function [vN_sO_vec,vN1_sO_vec,Bmat_vN1_sO] = compute_vth_sO_data(th_)
                    Th_v_mat = reshape(th_,[Plen_v nvar_N1]);
                    vN1_sO_vec = [  Th_v_mat' * lv_b_sO(:) ;
                                    Th_v_mat(:,2:end)' * dxl_b_sO(:) - l1x_b_sO*Th_v_mat(:,1) ];
                    vN_sO_vec = [vN1_sO_vec(1:nvar_N1) ; vN1_sO_vec((end-ndep+1):end) ];
                    de_l_sO_vec = vN1_sO_vec(1:nvar_N1)' * Jlv_b_sO;
                    de_Lam_0_sO_tns = zeros(Plen_v,nvar_N1,nvar_N1);
                    for ivar = 1:nvar_N1
                        de_Lam_0_sO_tns(:,ivar,ivar) = de_l_sO_vec';
                    end
                    de_dxl_sO_vec = vN1_sO_vec' * Jdxlv_b_sO;
                    de_Lam_dxu_sO_tns = zeros(Plen_v,nvar_N1,ndep_N1);
                    for idep = 1:ndep_N1
                        de_Lam_dxu_sO_tns(:,1,idep) = -reshape(Jl1xv_b_sO(idep,:,:),[Plen_v ndim_N1])*vN1_sO_vec;
                        de_Lam_dxu_sO_tns(:,idep+1,idep) = de_dxl_sO_vec';
                    end
                    Jv_0_sO_mat = Th_v_mat' * Jlv_b_sO' ;
                    Jv_dxu_sO_mat = Th_v_mat(:,2:end)' * Jdxlv_b_sO' ...
                                    - reshape(pagemtimes(Jl1xv_b_sO , Th_v_mat(:,1)),[ndep_N1,ndim_N1]);
                    Bmat_v0_sO = reshape(de_Lam_0_sO_tns,[ntheta_v nvar_N1])' - Jv_0_sO_mat * LamN1_v_mat_sO(1:nvar_N1,:);
                    Bmat_vdxu_sO = reshape(de_Lam_dxu_sO_tns,[ntheta_v ndep_N1])' - Jv_dxu_sO_mat * LamN1_v_mat_sO;
                    Bmat_vN1_sO = [Bmat_v0_sO ; Bmat_vdxu_sO];
                end
                function Vc_bse_out = build_local_commutative_basis(Theta_spc_,v1_N1_,Bv1_N1_sO_)
                    %{
                        note: dimYi = ndim_N1-(ivec-1) exceeds the rank of TT_sO_i (~ nvar_N1-ivec), so the
                        trailing TT.V columns carry ~zero transversal image. The transversal fraction
                        |TT theta|/|T theta| of each selected field is recorded in Vc_bse_out.tfrac.
                    %}
                    theta_Vc = zeros(ntheta_v,ndep_N1);
                    VN_c_spc_sO = zeros(ndim,ndep_N1);
                    [VN1_c_spc_sO,VN1_c_spc_sO_unit] = deal(zeros(ndim_N1,nvar_N1));
                    VN1_c_spc_sO(:,1) = v1_N1_;
                    VN1_c_spc_sO_unit(:,1) = v1_N1_ / norm(v1_N1_);
                    BVN1_c_sO = Bv1_N1_sO_;
                    tfrac = zeros(ndep_N1,1);
                    Tspc_N1v_sO_mat0_i0 = compute_sO_N1_Tspc_image(Theta_spc_);
                    for ivec = 1:ndep_N1
                        TT_sO_i = Tspc_N1v_sO_mat0_i0;
                        for iivec = ivec:-1:1 % Gramm-Schmidtt away current basis, traverse backwards for stability
                            TT_sO_i = TT_sO_i - VN1_c_spc_sO_unit(:,iivec) * ( VN1_c_spc_sO_unit(:,iivec)' * TT_sO_i );
                        end
                        TT_sO_i = P_JF_N1_sO*TT_sO_i; % project away Jacobian components
                        [TT_sO_svd_i, U_TT_sO_i] = Asvd_package(TT_sO_i); TT_sO_svd_i.U = U_TT_sO_i;
                        TT_sO_svds(ivec) = TT_sO_svd_i;
                        dimYi = ndim_N1-(ivec-1);
                        n_sO_svds_i = Asvd_package( ...
                            [ U_JF_N1_sO' ; VN1_c_spc_sO_unit(:,1:ivec)' ] * Tspc_N1v_sO_mat0_i0 * TT_sO_svd_i.V(:,1:dimYi) );
                        b_sO_svds_i = Asvd_package( ...
                            reshape(permute(BVN1_c_sO(:,:,1:ivec),[2 1 3]),ntheta_v,[])'*Theta_spc_* TT_sO_svd_i.V(:,1:dimYi) );
                        g_sO_svds(ivec) = Asvd_package([ ...
                            n_sO_svds_i.D';
                            b_sO_svds_i.D';
                        ]);
                        % extract null vector field, identify as next coordinate vector field
                        y_i = TT_sO_svd_i.V(:,1:dimYi)*g_sO_svds(ivec).V(:,end);
                        theta_Vc(:,ivec) = Theta_spc_*y_i;
                        tfrac(ivec) = norm(TT_sO_i*y_i)/max(norm(Tspc_N1v_sO_mat0_i0*y_i),realmin);
                        % compute local Lie brackets over Lambda space
                        [VN_c_spc_sO(:,ivec), VN1_c_spc_sO(:,ivec+1), BVN1_c_sO(:,:,ivec+1)] = ...
                            compute_vth_sO_data(theta_Vc(:,ivec));
                        VN1_c_spc_sO_unit(:,ivec+1) = VN1_c_spc_sO(:,ivec+1) ./ norm(VN1_c_spc_sO(:,ivec+1));
                    end
                    [Vc_bse_out,U_TT_i0] = Asvd_package(Tspc_N1v_sO_mat0_i0); Vc_bse_out.U = U_TT_i0;
                    Vc_bse_out.theta_Vc = theta_Vc;
                    Vc_bse_out.VN_c_spc_sO = VN_c_spc_sO;
                    Vc_bse_out.VN1_c_spc_sO = VN1_c_spc_sO;
                    Vc_bse_out.VN1_c_spc_sO_unit = VN1_c_spc_sO_unit;
                    Vc_bse_out.BVN1_c_sO = BVN1_c_sO;
                    Vc_bse_out.TT_sO_svds = TT_sO_svds;
                    Vc_bse_out.g_sO_svds = g_sO_svds;
                    Vc_bse_out.tfrac = tfrac;
                end
                function bout = compute_v0_sO_S_data(Thmat_)
                    % identifies principle non trivial vfield over S
                    bout = Asvd_package(vtns2mat(Proj_JFN1_S(Proj_tN1_S(comp_W_image(Thmat_)))));
                    bout.Theta_N_0 = Thmat_ * (bout.D / bout.s(1));
                    bout.theta_v_0 = bout.Theta_N_0(:,1);

                    [nu_0,~,mu_0] = compute_transversal_Tspace(bout.Theta_N_0, tN1_O_unit);
                    [mu_svd_0,U_mu_svd_0] = Asvd_package(mu_0); mu_svd_0.U = U_mu_svd_0; bout.mu_svd_0 = mu_svd_0;
                    [nu_svd_0,U_nu_svd_0] = Asvd_package(nu_0); nu_svd_0.U = U_nu_svd_0; bout.nu_svd_0 = nu_svd_0;

                    [ ~, vN1_sO_0, VN_S_0, B0_S_0, Bdxu_S_0, BN1_sO_0 ] = compute_vth_sO_S_data( bout.theta_v_0 );
                    bout.vN1_sO_0 = vN1_sO_0; bout.VN_S_0 = VN_S_0; bout.BN1_sO_0 = BN1_sO_0;

                    bout.B_v_S_svd_0 = Asvd_package(wrows([ ...
                        reshape(permute(B0_S_0,[2 1 3]),ntheta_v,nobs*nvar_N1)' ;
                        reshape(permute(Bdxu_S_0,[2 1 3]),ntheta_v,nobs*ndep_N1)' ;
                    ],opts.wB,1));

                    Hv_mat_0 = reshape(pagemtimes(reshape(bout.VN_S_0(1:nvar_N1,:),[1 nvar_N1 nobs]),Jltns_N1),[],nobs)';
                    Hv_0_YJl_svd = Asvd_package( Hv_mat_0 * Jl_N1_svd.YJl  );
                    Theta_f_spc = Jl_N1_svd.YJl * Hv_0_YJl_svd.V;
                    Hv_0_YJl_svd.Theta_xi_spc = Theta_f_spc(:,1:(Hv_0_YJl_svd.r));
                    Hv_0_YJl_svd.Theta_eta_spc = Theta_f_spc(:,(Hv_0_YJl_svd.r+1):end);
                    Hv_0_YJl_svd.theta_xi = Hv_0_YJl_svd.Theta_xi_spc*lsqminnorm(Hv_mat_0 * Hv_0_YJl_svd.Theta_xi_spc , ones(nobs,1));
                    bout.Hv_0_spc = Hv_0_YJl_svd;
                end

                % candidate coordinate chart at the origin, larger smooth function library
                Jlf_sO = lamf_sO_.Jl; % Jacobian of lambda library at the origin
                E_sO = Jlf_sO * D_Jlf_S; % gradients of candidate coordinate chart functions at origin
                [E_sO_svd,U_E_sO] = Asvd_package(E_sO); E_sO_svd.U = U_E_sO; % expected to be full rank
                theta_f_chart_sO = D_Jlf_S * E_sO_svd.V; % B = 1 + QN smooth functions with orthogonal gradients at origin
                Jf_chart_sO = Jlf_sO*theta_f_chart_sO; % nearly orthogonal gradient basis
                function JXi_coord_out = compute_local_canonical_coordinates(Vin_)
                    [JXi_coord_out,U_JXi_coord] = Asvd_package(Vin_(1:nvar_N1,:)' * Jf_chart_sO);
                    r_Jxi = JXi_coord_out.r;
                    if (r_Jxi < nvar_N1)
                        warning('LDmodel:JXi_rank', ...
                            'chart Jacobian at origin is rank deficient (r=%d < %d, cond=%.1e); canonical coordinates degenerate', ...
                            r_Jxi, nvar_N1, JXi_coord_out.s(1)/JXi_coord_out.s(end));
                    end
                    gxi_sO = JXi_coord_out.V(:,1:r_Jxi) * diag(1.0./JXi_coord_out.s(1:r_Jxi)) * U_JXi_coord(:,1:r_Jxi)'; % pseudo inverse of JXi
                    JXi_coord_out.theta_xi_sO = theta_f_chart_sO*gxi_sO; % parameters of smooth canonical coordinate functions
                    JXi_coord_out.Jxi_sO = Jlf_sO*JXi_coord_out.theta_xi_sO; % gradients at origin
                end

                %% ===========================================================
                %   bag of tricks : to be completed
                %       (LDsol.m ~1183 onwards: Gc_bse / Gn2_bse = compute_v0_sO_S_data(...),
                %        global commutativity Gv0c, build_local_commutative_basis,
                %        canonical coordinates, map_S_Xi, neighbour selection, sliding flow)
                %  ===========================================================

                flow_out = struct( ...
                    'tN_O_unit', tN_O_unit, ...
                    'tN1_O', tN1_O, ...
                    'tN1_O_unit', tN1_O_unit, ...
                    'JF_sO', JF_sO, ...
                    'JF_sO_svd', JF_sO_svd, ...
                    'P_JF_sO', P_JF_sO, ...
                    'JF_N1_sO', JF_N1_sO, ...
                    'JF_N1_sO_svd', JF_N1_sO_svd, ...
                    'P_JF_N1_sO', P_JF_N1_sO, ...
                    'LamN1_v_mat_sO', LamN1_v_mat_sO, ...
                    'G_N1_sO', G_N1_sO, ...
                    'B_tN1_sO', B_tN1_sO, ...
                    'DprN_mat_sO', DprN_mat_sO, ...
                    'E_sO_svd', E_sO_svd, ...
                    'theta_f_chart_sO', theta_f_chart_sO, ...
                    'Jf_chart_sO', Jf_chart_sO ...
                );
                flow_out.Jlv_S_svd = Jlv_S_svd;
                flow_out.Jdxlv_S_svd = Jdxlv_S_svd;
                flow_out.Jl1v_S_svd = Jl1v_S_svd;
                flow_out.Bt_svd = Bt_svd;
                flow_out.Bt2_svd = Bt2_svd;
                flow_out.Gn_svd = Gn_svd;
                flow_out.Gc_svd = Gc_svd;
                flow_out.Gn2_svd = Gn2_svd;
                % handles to the helper functions, for interactive development of the bag of tricks
                flow_out.fns = struct( ...
                    'Proj_tN1_S', @Proj_tN1_S, ...
                    'Proj_JFN1_S', @Proj_JFN1_S, ...
                    'compute_vTh_S', compute_vTh_S, ...
                    'compute_vNTh_S', compute_vNTh_S, ...
                    'comp_W_image', comp_W_image, ...
                    'compute_sO_Tspc_image', compute_sO_Tspc_image, ...
                    'compute_sO_N1_Tspc_image', compute_sO_N1_Tspc_image, ...
                    'compute_vth_sO_S_data', @compute_vth_sO_S_data, ...
                    'compute_vth_sO_data', @compute_vth_sO_data, ...
                    'compute_transversal_Tspace', @compute_transversal_Tspace, ...
                    'build_local_commutative_basis', @build_local_commutative_basis, ...
                    'compute_v0_sO_S_data', @compute_v0_sO_S_data, ...
                    'compute_local_canonical_coordinates', @compute_local_canonical_coordinates ...
                );
            end

            %% ---------------------------------------------------------------
            %   output
            %  ---------------------------------------------------------------
            mod_out = struct( ...
                'Smat', Smat, ...
                'ipts_crv', ipts_crv, ...
                'npts_per_crv', npts_per_crv, ...
                'ndep', ndep, ...
                'kor', kor, ...
                'Smat_N1', Smat_N1, ...
                'Hmat_N1', Hmat_N1, ...
                'inds_P_RN1', inds_P_RN1, ...
                'Rmat_N1', Rmat_N1, ...
                'DprN_mat', DprN_mat, ...
                'Gmat_N1', Gmat_N1, ...
                'vth_RN1_net', vth_RN1_net, ...
                'tau_uN_RN1_net', tau_uN_RN1_net, ...
                'J_tau_u_RN1', J_tau_u_RN1, ...
                'JF_N1', JF_N1 ...
            );
            mod_out.opts = opts;
            mod_out.Sobs = Sobs_;
            mod_out.fmap = fmap_N1;
            mod_out.fspace_N1 = fspace_N1;
            mod_out.fspace_RN1 = fspace_RN1;
            mod_out.fspace_RN1_info = fspace_RN1_info; % library rule, row counts, determinacy of R_net and G_net
            mod_out.lvs_N1 = lvs_N1; % N1 function library over S, Plen_N1 x nobs
            mod_out.lvs_RN1 = lvs_RN1; % vector field library over S, Plen_RN1 x nobs

            mod_out.Jl_N1_svd = Jl_N1_svd;
            mod_out.d2xl_N1_svd = d2xl_N1_svd;
            mod_out.DprN_svd = DprN_svd;
            mod_out.Rsvd_N1 = Rsvd_N1;
            mod_out.Rsvd_N1_net = Rsvd_N1_net;
            mod_out.RGsvd_N1_net = RGsvd_N1_net;

            mod_out.tauN_S_mat = tauN_S_mat;
            mod_out.tauN1_S_mat = tauN1_S_mat;
            mod_out.err_tau_u_tvf = err_tau_u_RN1_net;

            mod_out.Bsvd_t0_N1 = Bsvd_t0_N1;
            mod_out.Bsvd_tdxu_N1 = Bsvd_tdxu_N1;
            mod_out.Bsvd_tN_N1 = Bsvd_tN_N1;
            mod_out.Gsvd_N1 = Gsvd_N1;
            mod_out.Gsvd_N1_net_full = Gsvd_N1_net_full;

            % mod_out.JF_pge_svd = JF_pge_svd;

            mod_out.jt_O = jt_O;
            mod_out.f_O0 = f_O0;
            mod_out.vth_sO = vth_sO;
            mod_out.lamRN1_sO = lamRN1_sO;
            mod_out.Jtu_sO = Jtu_sO;
            mod_out.JtuN_sO = JtuN_sO;
            mod_out.lamN1_sO = lamN1_sO;
            mod_out.icrv_sO = icrv_sO;
            mod_out.s_O = s_O;
            mod_out.sNp1_O = sNp1_O;
            mod_out.t_O = t_O;
            mod_out.sol_O = sol_O;

            mod_out.flow_pckg = flow_pckg;
        end

        function [sol,f_s0_out,dxf_s0_out,vth_out,lam_out,Jtu_s0_out,JtuN_s0_out] = initialize_origin(s0_,fspc_,WR_,iP_,ndep0_)
            nvar_ = length(s0_(:));
            Plen_b = size(fspc_.Pmat(:,iP_),2);

            lam_out = adlam( fspc_, s0_ ); % full library of fspc_.Pmat, restricted to iP_ below
            vth_out = LDmodel.comp_LDTVF(WR_, reshape(lam_out.lrow_vals(iP_),[],1));
            [vTh_x,vTh_u] = deal( vth_out(1:Plen_b) , reshape(vth_out((Plen_b+1):end),Plen_b,[]) );
            f_s0_out = vTh_u' * (lam_out.lrow_vals(iP_))';

            lam_out = lam_out.prolong_jet_space( reshape(f_s0_out,[],1) );
            dxf_s0_out = vTh_u'*lam_out.dkxl(1,iP_)' - lam_out.lkx(:,iP_,1)*vTh_x;
            % J_tau_uN acts on the full library : embed the kept parameters, zeros elsewhere
            vth_full = zeros(size(fspc_.Pmat,2), nvar_);
            vth_full(iP_,:) = reshape(vth_out, Plen_b, nvar_);
            JtuN_s0_out = lam_out.J_tau_uN(vth_full(:));
            Jtu_s0_out = JtuN_s0_out(:,1:nvar_,1);

            sol = struct( ...
                'xu', s0_(:), ...
                'lam_v', lam_out, ...
                's', [ s0_(:) ; f_s0_out((end-ndep0_+1):end) ], ...
                'dNp1xu', dxf_s0_out( (end-ndep0_+1):end ), ...
                'WR', WR_, ...
                'iPv', iP_, ...
                'vth', vth_out, ...
                'JtuN', JtuN_s0_out ...
            );
            sol.tN = [1 ; sol.s((ndep0_+2):end) ; sol.dNp1xu(:)];
            sol.JF = [ sol.JtuN((end-ndep0_+1):end,1:nvar_,1) , -eye(ndep0_) ];
            sol.lamN1 = [];
            sol.lamRN1 = [];
        end

        %% -------------------------------------------------------------------
        %   linear algebra utilities
        %  -------------------------------------------------------------------
        function [fspace_out,info_out] = build_fspace_RN1(fspace_N1_,nobs_,ndep_,kor_,opts_)
            %{
                vector field coefficient library over the N1 base space (x, U), U = (u, ..., u^(N-1)).
                    default : start from the N1 library and pare the net order of the derivative
                        coordinates (u', ..., u^(N-1); u when N = 1) until G_net (N > 1) or
                        R (N = 1) is overdetermined (LDsol.model_solspace behaviour).
                    opts_.bor_total_max not NaN : takes precedence. Pmat is every monomial in the
                        N1 base coordinates of net (total) order <= bor_total_max, ordered by
                            1. net order,
                            2. number of derivative factors (u', ..., u^(N-1)),
                            3. weighted derivative order (sum of k over the u^(k) factors),
                            4. graded order of total_order_Pmat (x-heavy first),
                        so that every pared library is a prefix of Pmat. With opts_.bor_total_pare
                        (default true) the prefix is the longest one with fewer parameters than
                        G_net rows (R rows when N = 1) : every complete net order that fits, then the
                        fewest-derivative part of the next order. A prefix of this ordering is closed
                        under taking divisors, so its span does not depend on the coordinate map.
                fspace_out.Pmat is the full library handed to adlam; fspace_out.inds (= 1:Plen) is
                the kept prefix, and Plen / ntheta count the kept library only.
                info_out : rule, requested and used orders, sizes, row counts, determinacy
            %}
            nvar = ndep_ + 1;
            nvar_N1 = 1 + ndep_*kor_;
            mrow_R_net = nobs_*ndep_*(2*kor_-1); % R : ndep*kor rows, DprN : ndep*(kor-1) rows per observation
            mrow_G_net = nobs_*ndep_*kor_; % G : ndep rows, DprN : ndep*(kor-1) rows per observation
            if (kor_>1)
                [mrow_target,target_name] = deal(mrow_G_net,'G_net'); % R and G share the Lambda space
            else
                [mrow_target,target_name] = deal(mrow_R_net,'R');
            end
            bor_tot = NaN;
            if (isfield(opts_,'bor_total_max') && ~isempty(opts_.bor_total_max)), bor_tot = opts_.bor_total_max; end
            pare_tot = true;
            if (isfield(opts_,'bor_total_pare') && ~isempty(opts_.bor_total_pare)), pare_tot = logical(opts_.bor_total_pare); end

            [ord_complete,ord_partial,n_partial,n_shell] = deal(NaN,NaN,0,0);
            order_key = '';
            fspace_out = fspace_N1_;
            if (~isnan(bor_tot))
                if ((bor_tot < 1) || (bor_tot ~= round(bor_tot)))
                    error('LDmodel:build_fspace_RN1','bor_total_max must be NaN or a positive integer (got %g)',bor_tot);
                end
                Pmat = LDmodel.total_order_Pmat(bor_tot,nvar_N1);
                kder = [ 0 ; kron((0:(kor_-1))', ones(ndep_,1)) ]; % derivative order of each N1 base coordinate
                ord_net = sum(Pmat,1);
                n_der = sum(Pmat(kder>0,:),1);
                w_der = kder' * Pmat;
                [~,isrt] = sortrows([ ord_net(:) , n_der(:) , w_der(:) , (1:size(Pmat,2))' ]);
                Pmat = Pmat(:,isrt);
                ord_net = ord_net(isrt);
                order_key = 'net order, number of derivative factors, weighted derivative order, graded';
                Plen_full = size(Pmat,2);
                if (pare_tot)
                    Plen_keep = min(Plen_full, max(1, floor((mrow_target-1)/nvar_N1))); % nvar_N1*Plen < mrow_target
                else
                    Plen_keep = Plen_full;
                end
                fspace_out.bor = bor_tot; % largest single exponent, sets the univariate polynomial tables
                ord_last = ord_net(Plen_keep);
                n_last = sum(ord_net(1:Plen_keep) == ord_last);
                if (n_last == sum(ord_net == ord_last))
                    ord_complete = ord_last;
                else
                    [ord_complete,ord_partial] = deal(ord_last-1,ord_last);
                    [n_partial,n_shell] = deal(n_last,sum(ord_net == ord_last));
                end
                pared = (Plen_keep < Plen_full);
                if (~pared)
                    rule = sprintf('total order <= %d', bor_tot);
                elseif (isnan(ord_partial))
                    rule = sprintf('total order <= %d (pared from %d)', ord_complete, bor_tot);
                else
                    rule = sprintf('total order <= %d + %d/%d of order %d (pared from %d)', ...
                        ord_complete, n_partial, n_shell, ord_partial, bor_tot);
                end
            else
                Pmat = fspace_N1_.Pmat;
                if (kor_>1)
                    jder = (nvar+1):nvar_N1; % u', ..., u^(N-1)
                else
                    jder = 2:nvar_N1; % u
                end
                ord_der = sum(Pmat(jder,:),1);
                ord_i = max(ord_der);
                while ((mrow_target <= nvar_N1*size(Pmat,2)) && (ord_i>1))
                    ord_i = ord_i - 1;
                    keep = (ord_der <= ord_i);
                    Pmat = Pmat(:,keep);
                    ord_der = ord_der(keep);
                end
                rule = sprintf('derivative order <= %d', max(ord_der));
                Plen_full = size(Pmat,2);
                Plen_keep = Plen_full;
                pared = false;
            end
            fspace_out.Pmat = Pmat; % full library : this is what adlam prolongs
            fspace_out.Plen_full = Plen_full;
            fspace_out.inds = 1:Plen_keep; % kept prefix
            fspace_out.Plen = Plen_keep;
            fspace_out.ntheta = nvar_N1*Plen_keep;
            if (~isnan(bor_tot))
                fspace_out = adlam.init_fspace_family(fspace_out); % refresh family tables for the new bor
            end
            Pkeep = Pmat(:,1:Plen_keep);
            info_out = struct( ...
                'rule', rule, ...
                'bor_total_max', bor_tot, ... % requested net order (NaN : derivative order rule)
                'bor_total_pare', pare_tot, ...
                'pared', pared, ... % kept library is a strict prefix of the prolonged Pmat
                'order_complete', ord_complete, ... % every monomial of net order <= this is kept
                'order_partial', ord_partial, ... % net order of the partially kept shell (NaN if none)
                'n_partial', n_partial, ... % monomials kept from that shell
                'n_partial_shell', n_shell, ... % size of that shell
                'order_key', order_key, ...
                'Plen_full', Plen_full, ...
                'ntheta_full', nvar_N1*Plen_full, ...
                'Plen', Plen_keep, ...
                'ntheta', nvar_N1*Plen_keep, ...
                'inds', 1:Plen_keep, ...
                'max_total_order', max(sum(Pkeep,1)), ...
                'max_coord_order', max(Pkeep(:)), ...
                'target', target_name, ... % rows the pare is measured against
                'mrow_target', mrow_target, ...
                'mrow_R_net', mrow_R_net, ...
                'mrow_G_net', mrow_G_net, ...
                'R_net_overdetermined', (mrow_R_net > nvar_N1*Plen_keep), ...
                'G_net_overdetermined', (mrow_G_net > nvar_N1*Plen_keep) ...
            );
        end
        function Pmat_out = total_order_Pmat(ord_,d_)
            %{
                d_ x nchoosek(ord_+d_,d_) exponents of every monomial in d_ variables of net order <= ord_.
                Stars and bars : the sorted positions b_1 < ... < b_d of d_ bars among ord_+d_ slots give
                e_1 = b_1 - 1, e_i = b_i - b_{i-1} - 1 (the remaining ord_+d_-b_d slots are the slack).
                Columns are graded : constant first, then by net order, x-heavy first within an order.
            %}
            bpos = nchoosek(1:(ord_+d_), d_);
            E = diff([ zeros(size(bpos,1),1) , bpos ], 1, 2) - 1;
            E = sortrows([ sum(E,2) , -E ]);
            Pmat_out = -E(:,2:end)';
            Pmat_out(Pmat_out==0) = 0; % clear -0
        end
        function [Asvd_out,U_,V_] = Asvd_package(A_)
            dim_scl = max(size(A_));
            if (nargout==1)
                [~,S_,V_] = svd(A_,'econ');
            elseif (nargout==2)
                [U_,S_,V_] = svd(A_,'econ');
            else
                [U_,S_,V_] = svd(A_);
            end
            s_ = reshape(diag(S_),[],1); % output s_ is col vector
            r_ = sum(double(s_ > dim_scl*eps(S_(1)))); % default matlab tol
            Asvd_out = struct( ...
                'mrow', size(A_,1), ...
                'ncol', size(A_,2), ...
                'dim', length(s_), ...
                'r', r_, ...
                's', s_, ...
                'V', V_, ...
                'D',[ s_(:)' , zeros(1, size(V_,2)-length(s_) ) ] .* V_, ... % rowspace (domain) Y approx. basis
                'W',[(s_(end)./s_(:))',ones(1,size(V_,2)-length(s_))].*V_ ... % nullspace (kernal) K approx. basis
            );
        end
        function [Asvd_out,U_,V_] = A_page_svd_package(A_);
            [nArows,nAcols,nApges] = size(A_);
            [dim_mat,dim_scl] = bounds([nArows,nAcols]);
            if (nargout==1)
                [~,S_,V_] = pagesvd(A_,'econ');
            elseif (nargout==2)
                [U_,S_,V_] = pagesvd(A_,'econ');
            else
                [U_,S_,V_] = pagesvd(A_);
            end
            s_ = zeros(dim_mat,nApges);
            for ipge = 1:nApges, s_(:,ipge) = diag(S_(:,:,ipge)); end
            r_ = sum( double(s_ > dim_scl*eps(max(s_(1,:)))) , 1 );
            Asvd_out = struct( ...
                'mrow', nArows, ...
                'ncol', nAcols, ...
                'lpge', nApges, ...
                'dim', dim_mat, ...
                'r', r_, ...
                's', s_, ...
                'V', V_, ...
                'D', reshape([s_;zeros(size(V_,2)-dim_mat,nApges)],1,[],nApges).*V_, ... % rowspace (domain) Y approx. basis
                'W',reshape([s_(end,:)./max(s_,realmin);ones(size(V_,2)-dim_mat,nApges)],1,[],nApges).*V_ ... % nullspace (kernal) K approx. basis
            );
        end
        function A_out = weight_rows(A_,mode_,nrow_)
            switch mode_
                case 'none'
                    A_out = A_;
                case 'row'
                    nrm = sqrt(sum(A_.*A_,2));
                    nrm(nrm==0) = 1;
                    A_out = A_ ./ nrm;
                case 'obs' % unit Frobenius norm per observation block of nrow_ consecutive rows
                    [m,n] = size(A_);
                    Atns = permute(reshape(A_',n,nrow_,m/nrow_),[2 1 3]);
                    nrm = sqrt(sum(sum(Atns.*Atns,1),2));
                    nrm(nrm==0) = 1;
                    A_out = reshape(permute(Atns./nrm,[2 1 3]),n,m)';
                otherwise
                    error('LDmodel:weight_rows','unknown row weighting %s',mode_);
            end
        end
        function vth_out = comp_LDTVF(W_,lvs_)
            % LDTVF local parameter formula, theta* = W (lambda W^x)^T / | lambda W^x |^2, at each column of lvs_
            Plen_ = size(lvs_,1);
            vx_W = (W_(1:Plen_,:))' * lvs_;
            vth_out = W_ * (vx_W./sum(vx_W.*vx_W,1));
        end
        function [tau_out,J_out] = comp_tau_J_S(vth_,lvs_,dxl_,lNx_,Jl_,Jdxl_,Jl1x_)
            %{
                trivial vector field model and its Jacobian at every observation
                (vectorised adlam.J_tau_uN, N1 recast so kor = 1)
                tau_out : ndep_N1 x 2 x nobs,           (dU , d_x dU)
                J_out   : ndep_N1 x ndim_N1 x 2 x nobs, (J dU , J d_x dU)
            %}
            [Plen_,nobs_] = size(lvs_);
            [ndep_N1_,~,ndim_N1_,~] = size(Jl1x_);
            nvar_N1_ = 1+ndep_N1_;
            Thtns = reshape(vth_,Plen_,nvar_N1_,nobs_);
            th_x = Thtns(:,1,:); % Plen x 1 x nobs
            Th_u = Thtns(:,2:end,:); % Plen x ndep_N1 x nobs
            tau1 = pagemtimes(Th_u,'transpose',reshape(lvs_,Plen_,1,nobs_),'none'); % ndep_N1 x 1 x nobs
            tau2 = pagemtimes(Th_u,'transpose',reshape(dxl_,Plen_,1,nobs_),'none') - pagemtimes(lNx_,th_x);
            J1 = pagemtimes(Th_u - pagemtimes(th_x,'none',tau1,'transpose'),'transpose',Jl_,'transpose'); % ndep_N1 x nvar_N1 x nobs
            gl_thx = [ pagemtimes(Jl_,th_x) ; zeros(ndim_N1_-nvar_N1_,1,nobs_) ]; % ndim_N1 x 1 x nobs
            thx_Jl1x = reshape(sum(permute(Jl1x_,[1 3 2 4]) .* reshape(th_x,[1 1 Plen_ nobs_]),3),[ndep_N1_ ndim_N1_ nobs_]);
            J2 = pagemtimes(Th_u,'transpose',Jdxl_,'transpose') - thx_Jl1x - pagemtimes(tau2,'none',gl_thx,'transpose');
            tau_out = reshape(cat(2,tau1,tau2),[ndep_N1_ 2 nobs_]);
            J_out = zeros(ndep_N1_,ndim_N1_,2,nobs_);
            J_out(:,1:nvar_N1_,1,:) = reshape(J1,[ndep_N1_ nvar_N1_ 1 nobs_]);
            J_out(:,:,2,:) = reshape(J2,[ndep_N1_ ndim_N1_ 1 nobs_]);
        end
        function fmap_out = extend_coordinate_map(fmap_,ndep_,kor_)
            nvar_ = 1+ndep_;
            nvar_N1_ = 1+ndep_*kor_;
            a = fmap_.Omap_a(:);
            b = fmap_.Omap_b(:);
            if (length(a)==nvar_N1_)
                fmap_out = struct('Omap_a', a, 'Omap_b', b, 'mode', 'N1');
            elseif (length(a)==nvar_)
                % LDsol: derivative coordinates scale as a_u / a_x^k, no shift
                a_dk = reshape( (a(1)).^(-(1:(kor_-1))) .* ( a(2:end) .* ones(1,kor_-1) ) ,[],1 );
                fmap_out = struct( ...
                    'Omap_a', [ a ; a_dk ], ...
                    'Omap_b', [ b ; zeros((kor_-1)*ndep_,1) ], ...
                    'mode', '0' );
            else
                error('LDmodel:fmap','fmap must map (x,u) or all N1 base coordinates');
            end
        end

        %% -------------------------------------------------------------------
        %   local jets
        %  -------------------------------------------------------------------
        function jt_out = compute_cubic_Hermite_jet(sa_,va_,epsa_,sb_,vb_,epsb_,epsc_)
            ea = epsa_-epsc_; eb = epsb_-epsc_;
            ea_pow = ea .^ ( 0:3 );
            eb_pow = eb .^ ( 0:3 );
            Va = [ ...
                1 , ea_pow(2) , 0.5*ea_pow(3) , ea_pow(4)/6 ;
                0 , 1         , ea_pow(2)       , 0.5*ea_pow(3) ;
            ];
            Vb = [ ...
                1 , eb_pow(2) , 0.5*eb_pow(3) , eb_pow(4)/6 ;
                0 , 1         , eb_pow(2)       , 0.5*eb_pow(3) ;
            ];
            Vmat = [ Va ; Vb ];
            Umat = [
                [sa_,va_]' ;
                [sb_,vb_]' ;
            ];
            Amat = lsqminnorm(Vmat, Umat);
            jt_out = struct( ...
                'ea', ea, ...
                'eb', eb, ...
                'Vmat', Vmat, ...
                'Umat', Umat, ...
                'Amat', Amat ...
            );
        end
        function jt_out = compute_trivial_Hermite_jet(s0_,s1_,ndep_)
            %{
                two point Hermite interpolation of u and its derivatives about the midpoint xh.
                Solved in the scaled variable t = (x-xh)/h, h = (x1-x0)/2, so the Vandermonde
                system is O(1) conditioned; coefficients are returned as derivatives in x at xh.
            %}
            if (s0_(1) > s1_(1)) % enforce trivial flow in the positive direction
                s0 = s1_; s1 = s0_;
            else
                s0 = s0_; s1 = s1_;
            end
            x0 = s0(1);
            x1 = s1(1);
            u0mat = reshape(s0(2:end),ndep_,[]);
            u1mat = reshape(s1(2:end),ndep_,[]);
            kor = size(u0mat,2)-1;
            xh = 0.5*(x0+x1);
            h = x1-xh;

            Jor = 2*(kor+1) - 1;
            Jorp1 = Jor+1;
            Jorp1_h = Jorp1/2;

            p_z2J = 0:Jor;
            pm_Jor = (-1).^p_z2J;
            dh1_Jor = ones(1,Jorp1); % t1 = 1
            dh0_Jor = pm_Jor; % t0 = -1

            [V0,V1] = deal( zeros(Jorp1_h , Jorp1) );
            fJ = [1, cumprod( p_z2J(2:end) )];
            ch = fJ.^(-1);
            V1(1,:) = ch.*dh1_Jor;
            V0(1,:) = ch.*dh0_Jor;
            for i = 2:Jorp1_h % first derivative onwards
                ch(i:end) = ch(i:end) .* p_z2J( 2:(end-(i-1)+1) );
                V1(i,i:end) = ch(i:end) .* dh1_Jor( 1:(end-i+1) );
                V0(i,i:end) = ch(i:end) .* dh0_Jor( 1:(end-i+1) );
            end
            Vmat = [ V0 ; V1 ];
            hrow = repmat(h.^(0:(Jorp1_h-1))',2,1); % row i holds the (i-1)'th derivative
            hcol = h.^(-(0:Jor))'; % undo column scaling
            Amat = nan(Jorp1,ndep_);
            Umat = nan(Jorp1,ndep_);
            for i = 1:ndep_
                Umat(:,i) = [ u0mat(i,:)' ; u1mat(i,:)' ];
                Amat(:,i) = hcol .* lsqminnorm(Vmat, hrow .* Umat(:,i));
            end
            jt_out = struct( ...
                'xh', xh, ...
                'h', h, ...
                'fJ', fJ, ...
                'Vmat', Vmat, ...
                'cond_Vmat', cond(Vmat), ...
                'Umat', Umat, ...
                'Amat', Amat ...
            );
        end

        %% -------------------------------------------------------------------
        %   reporting
        %  -------------------------------------------------------------------
        function vprint(flag_,varargin)
            if (flag_)
                fprintf(varargin{:});
            end
        end
        function err_stats(prefix_,err_,ndep_,kor_)
            err_tol = 1e-3;
            err_inc = sort(err_(:));
            fprintf( '(%s err) [min,med,avg,max]=[%.1e,%.1e,%.1e,%.1e]. Success: [med,max] = [%d %d] \n', ...
                prefix_, err_inc(1), median(err_inc), mean(err_inc), err_inc(end), ...
                median(err_inc) < err_tol, err_inc(end) < err_tol );
            err_mat_min = min(err_,[],3);
            err_mat_med = median(err_,3);
            err_mat_avg = mean(err_,3);
            err_mat_max = max(err_,[],3);
            for q = 1:ndep_
                fprintf('   (q=%d [min,med,avg,max]) ',q);
                for k = 1:kor_
                    fprintf('   [%.2e %.2e %.2e %.2e]', ...
                        err_mat_min(q,k), err_mat_med(q,k), err_mat_avg(q,k), err_mat_max(q,k) );
                end
                fprintf('\n');
            end
        end
    end
end
