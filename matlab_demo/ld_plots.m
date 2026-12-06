%{
    ld_plots : plotting class for matlab_demo (LDmodel), built from matlab_processing/apv_plots.m.
    Keeps the apv_plots defaults (dark theme, hidden menu/toolbars, compact tiled layouts,
    LaTeX labels at 16 pt, legends EastOutside at 12-14 pt, normalised log-log singular value
    profiles labelled with rank and nuclear norm). plot_LDsol_model_summary is replaced by
    plot_model_summary for LDmodel output.
%}
classdef ld_plots
    properties (Constant)

        grey1 = [178/250, 186/250, 187/250];
        grey2 = [131/250, 145/250, 146/250];
        grey3 = [97/250, 106/250, 107/250];
        grey4 = [66/250, 73/250, 73/250];
        grey5 = [20/100 20/100 20/100];

        purple1 = [102/250, 0/250, 102/250];
        purple2 = [153/250, 0/250, 153/250];
        purple3 = [204/250, 0/250, 204/250];
        purple4 = [250/250, 0/250, 250/250];
        purple5 = [250/250, 50/250, 250/250];

        orange1 = [255/255 90/255 0];
        orange2 = [255/255 123/255 0];
        orange3 = [255/255 165/255 0];
        orange4 = [255/255 208/255 0];
        orange5 = [255/255 229/255 0];

        green1 = [88/250, 214/250, 141/250];
        green2 = [40/250, 180/250, 99/250];
        green3 = [34/250, 153/250, 84/250];
        green4 = [25/250, 111/250, 61/250];
        green5 = [0, 1, 0];

        blue1 = [120/250, 150/250, 250/250];
        blue2 = [52/250, 152/250, 219/250];
        blue3 = [39/250, 97/250, 141/250];
        blue4 = [10/250, 50/250, 150/250];
        blue5 = [0, 0, 1];

        red1 = [236/250, 112/250, 99/250];
        red2 = [192/250, 57/250, 43/250];
        red3 = [146/250, 43/250, 33/250];
        red4 = [100/250, 30/250 , 22/250];
        red5 = [1, 0 , 0];

        view_mat = [45, 45; 1, 0; 0, 90; 90, 0 ; 45, 0; 70, 10; -20, 10; -220, 10];

    end
    properties
        name;

        fig;
        axs;

        tile;
    end
    methods
        function obj = ld_plots(name_,grid_dim_,tile_dim_,origin_tile_,screen_)
            obj.name = name_;
            if (nargin == 2)
                posdim_specs_ = grid_dim_;
                obj = ld_plots.set_screen_posdim(obj,posdim_specs_);
            elseif (nargin == 4)
                obj = ld_plots.set_screen_posdim(obj,grid_dim_,tile_dim_,origin_tile_);
            elseif (nargin == 5)
                obj = ld_plots.set_screen_posdim(obj,grid_dim_,tile_dim_,origin_tile_,screen_);
            end
        end
        function axs_mat_out = axs_mat(obj)
            [tdim1,tdim2] = deal(obj.tile.GridSize(1),obj.tile.GridSize(2));
            axs_mat_out = (reshape(obj.axs,tdim2,tdim1))';
        end
        function obj_out = init_tiles_safe(obj,tdim1_,tdim2_)
            if (nargin==2)
                tdims = tdim1_;
                tdim1_=tdims(1);
                tdim2_=tdims(2);
            end
            if (~isempty(obj.axs))
                obj_out = obj;
            else
                obj_out = obj;
                clf(obj_out.fig);
                % figure(obj_out.fig);
                % obj_out.tile = subplot(tdim1_,tdim2_);
                obj_out.tile = tiledlayout(obj_out.fig,tdim1_,tdim2_,'TileSpacing','compact','Padding','compact');

                tile_num = tdim1_*tdim2_;
                obj_out.axs = gobjects(tile_num, 1);
                for i=1:tile_num
                    obj_out.axs(i) = nexttile(obj_out.tile);
                end
            end
        end
        function obj_out = set_subplots_safe(obj,dims_)
            if (~isempty(obj.axs))
                obj_out = obj;
            else
                obj_out = obj;
                clf(obj_out.fig);

                nax = size(dims_,1);
                obj_out.axs = gobjects(nax,1);

                for i = 1:nax
                    obj_out.axs(i) = subplot(dims_(i,1),dims_(i,2),dims_(i,3));
                end
            end
        end
        function obj_out = set_axes_safe(obj,dims_)
            if (~isempty(obj.axs))
                obj_out = obj;
            else
                obj_out = obj;
                clf(obj_out.fig);

                nax = size(dims_,1);
                obj_out.axs = gobjects(nax,1);

                for i = 1:nax
                    obj_out.axs(i) = axes('Position',dims_(i,:));
                end
            end
        end
        function show_toolbar(obj)
            set(obj.fig, 'ToolBar', 'Figure');
        end
        function show_menubar(obj)
            set(obj.fig, 'MenuBar', 'Figure');
        end
        function hide_toolbar(obj)
            set(obj.fig, 'ToolBar', 'none');
        end
        function hide_menubar(obj)
            set(obj.fig, 'MenuBar', 'none');
        end
        function axis_lims_out = get_axis_lims(obj)
            naxes = length(obj.axs);
            axis_lims_out = cell(naxes,1);
            for i = 1:naxes
                axis_lims_out{i} = axis(obj.axs(i));
            end
        end
        function set_axis_lims(obj,lims_)
            naxes = length(obj.axs);
            if (iscell(lims_))
                for i = 1:naxes
                    axis(obj.axs(i),lims_{i});
                end
            else
                for i = 1:naxes
                    axis(obj.axs(i),lims_);
                end
            end
        end

        function filename = write_figure(obj,type_,dir_,name_)
            if (nargin == 4)
                name = name_;
            else
                name = obj.name;
            end

            filename = [dir_ name '.' type_];

            if (strcmp(type_,'pdf'))
                exportgraphics(obj.fig,filename,'ContentType','vector');
            else
                exportgraphics(obj.fig,filename);
            end
        end
    end

    methods (Static)
        function [plt,plt_jspc] = plot_model_summary(p_,mod_,d_,tru_)
            %{
                model summary for LDmodel.model_solspace output
                    plt_jspc : jet space, observations | origin curve | s_O, plus the (N+1)'th
                               derivative of the tvf model against the observed/true values
                    plt      : 2 x 3 diagnostics
                        (1,1) singular values over parameter space
                        (1,2) singular values over base/jet space at the origin
                        (1,3) tvf invariants, | eta |_S - eta |_{s_O} |
                        (2,1) tvf error (model - observed), d^k_x u, k = 1..N
                        (2,2) (N+1)'th derivative error, model vs true (if tru_ given)
                        (2,3) Jacobian error, | JF_model - JF_true | / | JF_true | (if tru_ given)
                tru_ (optional) : struct with fields JF (ndep x ndim x nobs) and dNp1xu (ndep x nobs)
            %}
            has_tru = (nargin==4) && ~isempty(tru_);
            nobs = size(mod_.Smat,2);
            ndep = mod_.ndep;
            kor = mod_.kor;
            ndim = size(mod_.Smat,1);
            nvar_N1 = 1 + ndep*kor;

            %% jet space summary
            plt_jspc = ld_plots('jspc_model_summary', ...
                [ndep+1 1],...
                [ndep 1],[ndep 1], ...
                1);
            ncol_jspc = kor+2+(ndim==3); % plot_Sobs draws the 3D jet space in tile 3 when ndim = 3
            plt_jspc = plt_jspc.init_tiles_safe(ndep,ncol_jspc);
            plt_jspc.show_toolbar

            [plt_jspc,pspc,leg_S_1] = ld_plots.plot_Sobs(plt_jspc,mod_.Sobs,d_);
            pspc_i = pspc;
            pspc_i.Color = [1 1 1];
            [plt_jspc,~,leg_S_2] = ld_plots.plot_Sobs(plt_jspc, mod_.Sobs{mod_.icrv_sO},pspc_i);
            axs_mat = plt_jspc.axs_mat;
            % tvf tangent at the origin, drawn with x extent of 10% of the observed x range
            dx_t = 0.1*(max(mod_.Smat(1,:))-min(mod_.Smat(1,:)));
            ileg = 1;
            for k = 1:(kor+1)
                for i = 1:ndep
                    leg_S_1(ileg).DisplayName = ['$ (x , ' ld_plots.dkxui_str(k-1,i) ')|_S $'];
                    leg_S_2(ileg).DisplayName = ['$ (x , ' ld_plots.dkxui_str(k-1,i) ')|_{C_{\textrm{origin}}} $'];
                    leg_O = ld_plots.plot2D(axs_mat(i,k), mod_.sNp1_O(1), mod_.sNp1_O(1+(k-1)*ndep+i), ...
                        'none',[1 1 1],'o',ceil(1.5*pspc.MarkerSize), '$ s_O $');
                    ld_plots.plot_tvector(axs_mat(i,k), mod_.sNp1_O(1), mod_.sNp1_O(1+(k-1)*ndep+i), ...
                        dx_t, dx_t*mod_.sNp1_O(1+k*ndep+i), [1 1 1], '-', 'none');
                    legend(axs_mat(i,k), [ leg_S_1(ileg), leg_S_2(ileg), leg_O ], ...
                        'Interpreter', 'Latex', 'Location', 'EastOutside', 'NumColumns',1,'FontSize',12);
                    ileg = ileg + 1;
                end
            end
            % N+1'th derivative of the trivial vector field model
            xvec_S = mod_.Smat(1,:);
            dNp1u_mod = reshape(mod_.tau_uN_RN1_net((end-ndep+1):end,2,:),ndep,nobs);
            for i = 1:ndep
                axi = axs_mat(i,ncol_jspc);
                legs = gobjects(0);
                if (has_tru)
                    legs(end+1) = ld_plots.plot2D(axi, xvec_S, tru_.dNp1xu(i,:), 'none', pspc.Color, 'o', pspc.MarkerSize, ...
                        ['$ (x, ' ld_plots.dkxui_str(kor+1,i) ')|_S $ (true)']);
                end
                legs(end+1) = ld_plots.plot2D(axi, xvec_S, dNp1u_mod(i,:), 'none', ld_plots.orange3, 'o', ceil(0.4*pspc.MarkerSize), ...
                    ['$ (x, \Lambda_{' ld_plots.dkxui_str(kor+1,i) '} \vartheta)|_S $']);
                legs(end+1) = ld_plots.plot2D(axi, mod_.sNp1_O(1), mod_.sNp1_O(end-ndep+i), 'none', [1 1 1], 'o', ceil(1.5*pspc.MarkerSize), '$ s_O $');
                set(axi, 'TickLabelInterpreter','Latex', 'FontSize',16);
                xlabel(axi, '$$ x $$', 'Interpreter','Latex','FontSize',16);
                ylabel(axi, ['$$ ' ld_plots.dkxui_str(kor+1,i) ' $$'], 'Interpreter','Latex','FontSize',16);
                legend(axi, legs, 'Interpreter', 'Latex', 'Location', 'EastOutside', 'NumColumns',1,'FontSize',12);
            end

            %% model diagnostics
            plt = p_;
            plt = plt.init_tiles_safe(2,3);
            hold(plt.axs, 'on');
            box(plt.axs,'on');
            axs = plt.axs;
            axs_mat = plt.axs_mat;
            set(axs, ...
                'XScale', 'linear',  ...
                'TickLabelInterpreter','Latex', ...
                'FontSize',16 );
            plt.show_toolbar

            fp = mod_.flow_pckg;
            axi = axs_mat(1,1);
            title(axi, 'SVDs over parameter space', 'Interpreter','Latex','FontSize',12 );
            svds_i = { ...
                mod_.Jl_N1_svd , '$J_{\lambda_f} |_{ \{ s_j \} } ', 's'; ...
                mod_.Jl_N1_svd.H_YJl_svd , '$H_{\textrm{tvf}} Y_{J_{\lambda_f}}', 'p'; ...
                mod_.d2xl_N1_svd, '$d^2_x \lambda_v |_{ \{ s_j \} } ', '*'; ...
                mod_.DprN_svd, '$D_{\textrm{pr}}', 's'; ...
                mod_.Rsvd_N1, '$R^1', 'o'; ...
                mod_.Rsvd_N1_net, '$R^1_{\mathrm{net}}', 'd'; ...
                mod_.RGsvd_N1_net, '$[R^1_{\mathrm{net}} ; G]', 'h'; ...
                mod_.Bsvd_t0_N1,  '$B^{(0)}_{\tau}', 'x'; ...
                mod_.Bsvd_tdxu_N1,  '$B^{d_x u}_{\tau}', '+'; ...
                mod_.Bsvd_tN_N1,  '$B^{(1)}_{\tau}', '*'; ...
                mod_.Gsvd_N1,  '$G', '<'; ...
                mod_.Gsvd_N1_net_full,  '$G_{\mathrm{net}}', '>'; ...
                fp.Bt2_svd, '$[B^{(1)}_{\tau} ; d^2_x \lambda_v]', '^'; ...
                fp.Gc_svd, '$G_{\mathrm{com}}', 'v'; ...
                fp.Gn2_svd, '$[G_{\mathrm{net}} ; d^2_x \lambda_v]', 'o'; ...
                fp.Jlv_S_svd, '$J_{\lambda_v} |_{ \{ s_j \} } ', 'x'; ...
                fp.Jdxlv_S_svd, '$J_{d_x \lambda_v} |_{ \{ s_j \} } ', '+'; ...
                fp.Jl1v_S_svd, '$J_{\lambda^{(1)}_v} |_{ \{ s_j \} } ', '*'; ...
            };
            ld_plots.plot_labelled_svds(axi,svds_i,'EastOutside',true);

            axi = axs_mat(1,2);
            title(axi, 'SVDs over base/jet space', 'Interpreter','Latex','FontSize',12 );
            svds_i = { ...
                mod_.Jl_N1_svd.gEta_tvf_YJl_sO_svd, '$\nabla^{(0)} ( \eta_i )_{i=1}^{\rho} ', 's'; ...
                fp.E_sO_svd, '$E', '*'; ...
                fp.JF_sO_svd, '$JF|_{s_O} ', 'v'; ...
                fp.JF_N1_sO_svd, '$JF^{(\mathbf 1)}|_{s_O}', '^'; ...
            };
            ld_plots.plot_labelled_svds(axi,svds_i,'EastOutside',true);

            axi = axs_mat(1,3);
            title(axi, ['tvf canonical dependent coordinates, $ \mathbf{\tau} \cdot \nabla \eta_{\textrm{tvf}} = d_{x} (\eta_{\textrm{tvf}}) = 0 $'], ...
                'Interpreter','Latex','FontSize',12 );
            % filled : variation along each observed curve (deviation from the curve median), which
            %          is what tvf invariance asserts; small grey : deviation from the value at s_O
            %          (as in apv_plots), which also measures the spread of invariants across curves
            Eta_S = mod_.Jl_N1_svd.Eta_tvf_S; % nobs x (nvar_N1-1)
            nleg_i = size(Eta_S,2);
            dEta_crv = zeros(size(Eta_S));
            for icrv = 1:size(mod_.ipts_crv,2)
                ii = mod_.ipts_crv(1,icrv):mod_.ipts_crv(2,icrv);
                dEta_crv(ii,:) = abs(Eta_S(ii,:) - median(Eta_S(ii,:),1));
            end
            cmat_i = cool(nleg_i);
            leg_i = gobjects(nleg_i+1,1);
            for i = 1:nleg_i
                plt_O_i = ld_plots.plot2D(axi, xvec_S, abs(Eta_S(:,i)' - mod_.Jl_N1_svd.Eta_tvf_sO(i)), ...
                    'none', ld_plots.grey2, '.', ceil(0.5*pspc.MarkerSize), ...
                    '$ | \eta_{\textrm{tvf}}^{i} |_S - \eta_{\textrm{tvf}}^{i} |_{s_O} | $');
                leg_i(i) = ld_plots.plot2D(axi, xvec_S, dEta_crv(:,i)', ...
                    'none', cmat_i(i,:), 'o', pspc.MarkerSize, ['$ \eta_{\textrm{tvf}}^{' num2str(i) '}$ (along curves)']);
            end
            leg_i(end) = plt_O_i;
            legend(axi, leg_i,'Location', 'EastOutside', 'Interpreter', 'Latex', 'NumColumns',1,'FontSize',14);
            set(axi, 'XScale', 'linear' , 'YScale', 'log' );
            xlabel(axi, '$ x $', 'Interpreter','Latex','FontSize',16);
            ylabel(axi, '$ \left| \eta^i_{\textrm{tvf}} |_{C} - \textrm{med}_{C}\, \eta^i_{\textrm{tvf}} \right| $', 'Interpreter','Latex','FontSize',16);

            axi = axs_mat(2,1);
            title(axi, 'trivial vector field error', 'Interpreter','Latex','FontSize',12 );
            cmat_i = hsv(kor*ndep);
            leg_i = gobjects(kor*ndep,1);
            ileg = 1;
            for k = 1:kor
                for i = 1:ndep
                    leg_i(ileg) = ld_plots.plot2D(axi, xvec_S, reshape(mod_.err_tau_u_tvf(i,k,:),1,[]), ...
                        'none', cmat_i(ileg,:), 'o', pspc.MarkerSize, ['$ d^' num2str(k) '_x u_' num2str(i) '$']);
                    ileg = ileg+1;
                end
            end
            set(axi, 'XScale', 'linear' , 'YScale', 'linear' );
            xlabel(axi, '$ x $', 'Interpreter','Latex','FontSize',16);
            ylabel(axi, '$ d^k_x u_i $ error (tvf model - observed)', 'Interpreter','Latex','FontSize',16);
            legend(axi, leg_i,'Location', 'EastOutside', 'Interpreter', 'Latex', 'NumColumns',1,'FontSize',14);

            if (has_tru)
                axi = axs_mat(2,2);
                title(axi, ['$(N+1)$''th derivative error'], 'Interpreter','Latex','FontSize',12 );
                cmat_i = hsv(ndep);
                leg_i = gobjects(ndep,1);
                for i = 1:ndep
                    leg_i(i) = ld_plots.plot2D(axi, xvec_S, ...
                        abs(dNp1u_mod(i,:) - tru_.dNp1xu(i,:))./max(abs(tru_.dNp1xu(i,:))), ...
                        'none', cmat_i(i,:), 'o', pspc.MarkerSize, ['$ ' ld_plots.dkxui_str(kor+1,i) ' $']);
                end
                set(axi, 'XScale', 'linear' , 'YScale', 'log' );
                xlabel(axi, '$ x $', 'Interpreter','Latex','FontSize',16);
                ylabel(axi, '$ | \Lambda_{d^{N+1}_x u_i} \vartheta - d^{N+1}_x u_i | / \| d^{N+1}_x u_i \|_\infty $', 'Interpreter','Latex','FontSize',16);
                legend(axi, leg_i,'Location', 'EastOutside', 'Interpreter', 'Latex', 'NumColumns',1,'FontSize',14);

                axi = axs_mat(2,3);
                title(axi, 'Jacobian of the system error', 'Interpreter','Latex','FontSize',12 );
                JF_err = abs(mod_.JF_N1 - tru_.JF); % ndep x ndim x nobs
                JF_scl = max(max(abs(tru_.JF),[],3),[],1); % 1 x ndim, column scales
                JF_scl(JF_scl==0) = 1;
                cmat_i = hsv(ndep*nvar_N1);
                leg_i = gobjects(ndep*nvar_N1,1);
                ileg = 1;
                jlbl = @(j_) ld_plots.jet_coord_str(j_,ndep);
                for i = 1:ndep
                    for j = 1:nvar_N1
                        leg_i(ileg) = ld_plots.plot2D(axi, xvec_S, reshape(JF_err(i,j,:),1,[])/JF_scl(j), ...
                            'none', cmat_i(ileg,:), 'o', ceil(0.75*pspc.MarkerSize), ...
                            ['$ \partial_{' jlbl(j) '} F_{' num2str(i) '} $']);
                        ileg = ileg+1;
                    end
                end
                set(axi, 'XScale', 'linear' , 'YScale', 'log' );
                xlabel(axi, '$ x $', 'Interpreter','Latex','FontSize',16);
                ylabel(axi, '$ | J_F - J_F^{\textrm{true}} | / \| J_F^{\textrm{true}} \|_\infty $', 'Interpreter','Latex','FontSize',16);
                legend(axi, leg_i,'Location', 'EastOutside', 'Interpreter', 'Latex', 'NumColumns',1+(ileg>12),'FontSize',12);
            else
                axis(axs_mat(2,2),'off');
                axis(axs_mat(2,3),'off');
            end
        end

        %% ---------------------------------------------------------------
        %   additional views (data, spectra, canonical coordinates)
        %  ---------------------------------------------------------------
        function plt = plot_jet_views(p_,mod_,d_,tru_)
            %{
                (1) 3D projection of the observed jet space with tvf model tangents
                (2) surrogate right hand side over the two most sensitive base coordinates
                (3) error of the surrogate against the generating equation (if tru_.f given)
                tru_ (optional) : struct with fields f (handle, as dat_true.f) and name
            %}
            has_tru = (nargin==4) && ~isempty(tru_) && isfield(tru_,'f');
            [ndep,kor] = deal(mod_.ndep,mod_.kor);
            ndep_N1 = ndep*kor;
            nvar_N1 = 1+ndep_N1;
            Smat = mod_.Smat;
            nobs = size(Smat,2);
            ncrv = size(mod_.ipts_crv,2);
            q = 1; % dependent variable shown
            iuk = @(k_,q_) 1 + k_*ndep + q_; % row of u_q^(k) in Smat
            dNp1_mod = reshape(mod_.tau_uN_RN1_net((end-ndep+1):end,2,:),ndep,nobs);
            ii_O = mod_.ipts_crv(1,mod_.icrv_sO):mod_.ipts_crv(2,mod_.icrv_sO);

            plt = p_.init_tiles_safe(1,3);
            hold(plt.axs,'on');
            box(plt.axs,'on');
            set(plt.axs,'TickLabelInterpreter','Latex','FontSize',16);
            plt.show_toolbar
            axs = plt.axs;

            %% (1) 3D jet space projection with tvf tangents
            if (kor==1)
                ijet = [1, iuk(0,q), iuk(1,q)];
                dabc = [ ones(1,nobs) ; Smat(iuk(1,q),:) ; dNp1_mod(q,:) ];
                lbls = { 'x', ld_plots.dkxui_str(0,q), ld_plots.dkxui_str(1,q) };
            else
                ijet = [iuk(kor-2,q), iuk(kor-1,q), iuk(kor,q)];
                dabc = [ Smat(iuk(kor-1,q),:) ; Smat(iuk(kor,q),:) ; dNp1_mod(q,:) ];
                lbls = { ld_plots.dkxui_str(kor-2,q), ld_plots.dkxui_str(kor-1,q), ld_plots.dkxui_str(kor,q) };
            end
            axi = axs(1);
            for icrv = 1:ncrv
                ii = mod_.ipts_crv(1,icrv):mod_.ipts_crv(2,icrv);
                h_S = plot3(axi, Smat(ijet(1),ii), Smat(ijet(2),ii), Smat(ijet(3),ii), ...
                    'LineStyle', '-', 'LineWidth', 0.5, 'Color', d_.Color, ...
                    'Marker', 'o', 'MarkerSize', ceil(0.6*d_.MarkerSize), ...
                    'MarkerFaceColor', d_.Color, 'MarkerEdgeColor', [0 0 0], ...
                    'HandleVisibility', 'off');
            end
            h_S.HandleVisibility = 'on'; h_S.DisplayName = '$ S $ (observed curves)';
            plot3(axi, Smat(ijet(1),ii_O), Smat(ijet(2),ii_O), Smat(ijet(3),ii_O), ...
                'LineStyle', '-', 'LineWidth', 1, 'Color', [1 1 1], ...
                'Marker', 'o', 'MarkerSize', ceil(0.6*d_.MarkerSize), ...
                'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0 0 0], ...
                'DisplayName', '$ C_{\textrm{origin}} $');
            plot3(axi, mod_.sNp1_O(ijet(1)), mod_.sNp1_O(ijet(2)), mod_.sNp1_O(ijet(3)), ...
                'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', ceil(2*d_.MarkerSize), ...
                'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0 0 0], 'DisplayName', '$ s_O $');
            rng_abc = max(Smat(ijet,:),[],2) - min(Smat(ijet,:),[],2);
            rng_abc(rng_abc==0) = 1;
            iq = 1:max(1,floor(nobs/150)):nobs;
            vq = dabc(:,iq)./rng_abc;
            vq = 0.06*vq./sqrt(sum(vq.^2,1));
            quiver3(axi, Smat(ijet(1),iq), Smat(ijet(2),iq), Smat(ijet(3),iq), ...
                vq(1,:)*rng_abc(1), vq(2,:)*rng_abc(2), vq(3,:)*rng_abc(3), 0, ...
                'Color', ld_plots.orange3, 'LineWidth', 1.0, 'MaxHeadSize', 0.4, ...
                'DisplayName', '$ \tau $ (LDTVF model)');
            xlabel(axi, ['$$ ' lbls{1} ' $$'], 'Interpreter','Latex','FontSize',16);
            ylabel(axi, ['$$ ' lbls{2} ' $$'], 'Interpreter','Latex','FontSize',16);
            zlabel(axi, ['$$ ' lbls{3} ' $$'], 'Interpreter','Latex','FontSize',16);
            title(axi, 'jet space and trivial vector field', 'Interpreter','Latex','FontSize',14);
            view(axi, ld_plots.view_mat(6,:));
            grid(axi,'on');
            legend(axi, 'Interpreter','Latex','Location','NorthOutside','NumColumns',2,'FontSize',12);

            %% (2) surrogate right hand side over the two most sensitive base coordinates
            SN1 = Smat(1:nvar_N1,:);
            JFq = reshape(mod_.JF_N1(q,1:nvar_N1,:),nvar_N1,nobs);
            rngN1 = max(SN1,[],2)-min(SN1,[],2);
            rngN1(rngN1==0) = 1;
            sens = median(abs(JFq),2).*rngN1;
            [~,isrt] = sort(sens,'descend');
            jab = sort(isrt(1:2))';
            ng = 61;
            gvec = @(j_) linspace(min(SN1(j_,:))-0.05*rngN1(j_), max(SN1(j_,:))+0.05*rngN1(j_), ng);
            [GA,GB] = meshgrid(gvec(jab(1)), gvec(jab(2)));
            Sg = zeros(nvar_N1,ng*ng);
            Sg(jab(1),:) = GA(:)';
            Sg(jab(2),:) = GB(:)';
            % held base coordinates follow the observations : natural neighbour interpolation over the
            % (range normalised) chosen pair, nearest observation outside their convex hull
            znrm = @(v_,j_) (v_ - min(SN1(j_,:)))/rngN1(j_);
            [zab,iu] = unique([znrm(SN1(jab(1),:),jab(1)) ; znrm(SN1(jab(2),:),jab(2))]','rows');
            zg = [znrm(GA(:),jab(1)) , znrm(GB(:),jab(2))];
            ihold = setdiff(1:nvar_N1,jab);
            for j = ihold
                Fint = scatteredInterpolant(zab(:,1), zab(:,2), SN1(j,iu)', 'natural', 'nearest');
                Sg(j,:) = Fint(zg(:,1),zg(:,2))';
            end
            P = mod_.fspace_RN1.Plen;
            iP = mod_.inds_P_RN1; % kept prefix of the prolonged library
            Lg = zeros(P,ng*ng);
            for ig = 1:(ng*ng)
                lg = adlam(mod_.fspace_RN1, Sg(:,ig));
                Lg(:,ig) = reshape(lg.lrow_vals(iP),[],1);
            end
            thg = LDmodel.comp_LDTVF(mod_.RGsvd_N1_net.W, Lg);
            iblk = (ndep_N1-ndep+q)*P + (1:P); % parameters of the u^(N-1)_q component, whose tvf image is u^(N)_q
            Fhat = reshape(sum(Lg.*thg(iblk,:),1),ng,ng);
            fscl = max(abs(Smat(iuk(kor,q),:)));
            if (has_tru)
                ftru = tru_.f([ Sg ; zeros(ndep,ng*ng) ]);
                Egrd = reshape(log10(max(abs(Fhat(:)'-ftru(q,:))/fscl, eps)),ng,ng);
                cb_lbl = '$ \log_{10} | \hat f - f | / \max_S | u^{(N)} | $';
            else
                Egrd = Fhat;
                cb_lbl = '$ \hat f $';
            end
            lab_ab = { ld_plots.jet_coord_str(jab(1),ndep), ld_plots.jet_coord_str(jab(2),ndep) };
            axi = axs(2);
            fobs = Smat(iuk(kor,q),:);
            zlim_f = [min(fobs) max(fobs)] + [-0.5 0.5]*max(max(fobs)-min(fobs),eps);
            Fhat_plt = Fhat;
            Fhat_plt((Fhat<zlim_f(1)) | (Fhat>zlim_f(2))) = NaN; % clip the far extrapolation
            surf(axi, GA, GB, Fhat_plt, Egrd, 'EdgeColor', 'none', 'FaceAlpha', 0.85, ...
                'DisplayName', '$ \hat f $ over the chosen pair');
            plot3(axi, SN1(jab(1),:), SN1(jab(2),:), Smat(iuk(kor,q),:), ...
                'LineStyle','none','Marker','o','MarkerSize',ceil(0.5*d_.MarkerSize), ...
                'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','observations');
            plot3(axi, mod_.s_O(jab(1)), mod_.s_O(jab(2)), mod_.s_O(iuk(kor,q)), ...
                'LineStyle','none','Marker','o','MarkerSize',ceil(2*d_.MarkerSize), ...
                'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','$ s_O $');
            colormap(axi, turbo);
            if (has_tru), clim(axi, [-16 0]); end % common error scale across test cases
            cb = colorbar(axi);
            cb.Label.String = cb_lbl; cb.Label.Interpreter = 'latex'; cb.TickLabelInterpreter = 'latex'; cb.Label.FontSize = 14;
            xlabel(axi, ['$$ ' lab_ab{1} ' $$'], 'Interpreter','Latex','FontSize',16);
            ylabel(axi, ['$$ ' lab_ab{2} ' $$'], 'Interpreter','Latex','FontSize',16);
            zlabel(axi, ['$$ ' ld_plots.dkxui_str(kor,q) ' = \hat f_{' num2str(q) '} $$'], 'Interpreter','Latex','FontSize',16);
            title(axi, 'recovered right hand side (surrogate equation)', 'Interpreter','Latex','FontSize',14);
            zlim(axi, zlim_f);
            view(axi, [-35 25]);
            grid(axi,'on');
            legend(axi, 'Interpreter','Latex','Location','NorthOutside','NumColumns',3,'FontSize',12);

            %% (3) error map
            axi = axs(3);
            surf(axi, GA, GB, Egrd, 'EdgeColor', 'none', 'HandleVisibility','off');
            ztop = max(Egrd(:))+1;
            plot3(axi, SN1(jab(1),:), SN1(jab(2),:), ztop*ones(1,nobs), ...
                'LineStyle','none','Marker','o','MarkerSize',ceil(0.5*d_.MarkerSize), ...
                'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','observations');
            plot3(axi, mod_.s_O(jab(1)), mod_.s_O(jab(2)), ztop, ...
                'LineStyle','none','Marker','o','MarkerSize',ceil(2*d_.MarkerSize), ...
                'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','$ s_O $');
            view(axi, 2);
            colormap(axi, turbo);
            if (has_tru), clim(axi, [-16 0]); end
            cb = colorbar(axi);
            cb.Label.String = cb_lbl; cb.Label.Interpreter = 'latex'; cb.TickLabelInterpreter = 'latex'; cb.Label.FontSize = 14;
            axis(axi,'tight');
            xlabel(axi, ['$$ ' lab_ab{1} ' $$'], 'Interpreter','Latex','FontSize',16);
            ylabel(axi, ['$$ ' lab_ab{2} ' $$'], 'Interpreter','Latex','FontSize',16);
            title(axi, 'surrogate error, top view', 'Interpreter','Latex','FontSize',14);
            legend(axi, 'Interpreter','Latex','Location','NorthOutside','NumColumns',2,'FontSize',12);

            %% caption
            nm = ld_plots.case_name(tru_);
            cap = { ...
                ['\textbf{Jet space views.}~' nm ' ($N = ' num2str(kor) '$, $Q = ' num2str(ndep) '$), $M = ' num2str(nobs) '$ observations on ' num2str(ncrv) ...
                 ' curves; the jet space $J^N$ has coordinates $s = (x, u, u^{(1)}, \ldots, u^{(N)})$ and the solution manifold is $S = \{ s : u^{(N)} = f(x, u, \ldots, u^{(N-1)}) \}$.'], ...
                ['\textbf{Left:}~projection of the observations onto $(' lbls{1} ', ' lbls{2} ', ' lbls{3} ')$ (green: observed curves, white: origin curve and $s_O$). ' ...
                 'Orange arrows: the trivial vector field $\tau = \partial_x + \sum_{k<N} u^{(k+1)} \partial_{u^{(k)}} + \hat f \, \partial_{u^{(N)}}$ recovered at each observation,'], ...
                ['drawn at fixed length in axis-normalised units. Its last component $\hat u^{(N+1)}$ is never observed: it is the prolongation of the local parameters ' ...
                 '$\theta^*(s) = W (\lambda(s) W^x)^T / \| \lambda(s) W^x \|^2$, $W = V \bar\Sigma^{-1}$ (LDTVF formula).'], ...
                ['\textbf{Middle:}~the recovered right hand side $\hat f(s) = \lambda(s) \, \theta^*_{u^{(N-1)}}(s)$ (the $u^{(N-1)}$ block of $\theta^*$, since $v_x = \lambda \theta^*_x = 1$), evaluated off the data on a grid over the two base coordinates ' ...
                 'with the largest sensitivity $\mathrm{med}_S | \partial f / \partial s_j | \cdot \mathrm{range}(s_j)$,'], ...
                ['here $(' lab_ab{1} ', ' lab_ab{2} ')$. Every other base coordinate is interpolated from the observations (natural neighbour, nearest observation outside their hull), ' ...
                 'so the surface passes through the data; values far outside the observed range of $u^{(N)}$ are clipped.'], ...
                ['\textbf{Right:}~the same error map from above, $\log_{10} | \hat f - f | / \max_S | u^{(N)} |$ against the generating equation. The ratio and tangency conditions are imposed only at the observations, ' ...
                 'and $\theta^*(s)$ is a pointwise weighted average of near-null right singular vectors,'], ...
                ['so the surrogate is accurate on and near the observed curves and is an unconstrained extrapolation away from them; when $f$ lies in the span of the library ' ...
                 '(e.g. a linear or low-degree polynomial equation) it is exact to rounding everywhere. The colour scale is common to all test cases.'] ...
            };
            ld_plots.add_caption(plt,cap,0.21);
        end
        function plt = plot_svd_views(p_,mod_,d_,tru_)
            %{
                (1) numerical kernel dimension vs threshold for the stacked condition matrices
                (2) NSPI diagonal and LDTVF weights over the right singular vectors
                (3) location of the recovered tvf parameters in each right singular basis
            %}
            [ndep,kor] = deal(mod_.ndep,mod_.kor);
            nobs = size(mod_.Smat,2);
            fp = mod_.flow_pckg;
            plt = p_.init_tiles_safe(1,3);
            hold(plt.axs,'on');
            box(plt.axs,'on');
            set(plt.axs,'TickLabelInterpreter','Latex','FontSize',16);
            plt.show_toolbar
            axs = plt.axs;

            svds_i = { ...
                mod_.Rsvd_N1_net, '$R_{\mathrm{net}} = [R ; D_{\textrm{pr}}]$', 'd'; ...
                mod_.RGsvd_N1_net, '$[R_{\mathrm{net}} ; G]$', 'h'; ...
                mod_.Gsvd_N1_net_full, '$G_{\mathrm{net}} = [G ; D_{\textrm{pr}}]$', '>'; ...
                mod_.Bsvd_tN_N1, '$B_{\tau}$', '*'; ...
                fp.Gc_svd, '$G_{\mathrm{com}} = [G_{\mathrm{net}} ; B_\tau ; d^2_x \lambda]$', 'v'; ...
                fp.Gn2_svd, '$[G_{\mathrm{net}} ; d^2_x \lambda]$', 'o'; ...
            };
            nsvd = size(svds_i,1);
            cmat = hsv(nsvd);

            %% (1) kernel dimension vs threshold
            axi = axs(1);
            epsg = logspace(-18,0,400);
            for i = 1:nsvd
                s_i = svds_i{i,1}.s/svds_i{i,1}.s(1);
                kap_i = sum(s_i(:) <= epsg, 1);
                stairs(axi, epsg, kap_i, 'Color', cmat(i,:), 'LineWidth', 1.5, 'DisplayName', svds_i{i,2});
            end
            tol_R = max(mod_.Rsvd_N1_net.mrow,mod_.Rsvd_N1_net.ncol)*eps(1);
            xline(axi, tol_R, '--', 'Color', [1 1 1], 'LineWidth', 1, 'DisplayName', '$\max(m,n)\,\epsilon$');
            yline(axi, 1+ndep*kor, ':', 'Color', [1 1 1], 'LineWidth', 1.5, 'DisplayName', '$\dim S = 1+QN$');
            set(axi, 'XScale','log', 'YScale','log');
            ylim(axi, [0.8 max(cellfun(@(s_) s_.dim, svds_i(:,1)))]);
            xlabel(axi, '$ \varepsilon $', 'Interpreter','Latex','FontSize',16);
            ylabel(axi, '$ \kappa(\varepsilon) = \# \{ i : \sigma_i / \sigma_1 \le \varepsilon \} $', 'Interpreter','Latex','FontSize',16);
            title(axi, 'numerical kernel dimension vs threshold', 'Interpreter','Latex','FontSize',14);
            legend(axi, 'Interpreter','Latex','Location','NorthWest','NumColumns',1,'FontSize',12);

            %% (2) NSPI diagonal and LDTVF weights
            axi = axs(2);
            RG = mod_.RGsvd_N1_net;
            C = RG.ncol;
            jj = 1:numel(RG.s);
            nspi = RG.s(end)./RG.s(:);
            P = mod_.fspace_RN1.Plen;
            Wx = RG.W(1:P,:);
            gam_O = reshape(mod_.lamRN1_sO.lrow_vals(mod_.inds_P_RN1),1,[]) * Wx; % 1 x C
            w_O = gam_O.^2/sum(gam_O.^2);
            Wx_R = mod_.Rsvd_N1_net.W(1:P,:);
            gam_S = mod_.lvs_RN1' * Wx_R; % nobs x C
            w_S = gam_S.^2 ./ sum(gam_S.^2,2);
            w_S_med = median(w_S,1);
            neff_O = 1/sum(w_O.^2);
            neff_S = median(1./sum(w_S.^2,2));
            ktail = @(n_) (n_:-1:1); % position counted from the tail of the spectrum, k = C - j + 1
            plot(axi, ktail(numel(jj)), nspi, ':', 'Color', ld_plots.grey2, 'LineWidth', 1.5, ...
                'DisplayName', '$ \sigma_C / \sigma_j $ of $[R_{\mathrm{net}} ; G]$ (NSPI)');
            plot(axi, ktail(numel(w_O)), w_O, 'LineStyle','none', 'Marker','o', 'MarkerSize', ceil(0.6*d_.MarkerSize), ...
                'Color', ld_plots.orange3, 'MarkerFaceColor', ld_plots.orange3, 'MarkerEdgeColor', [0 0 0], ...
                'DisplayName', ['$ w_j(s_O) $, $[R_{\mathrm{net}} ; G]$, $N_{\mathrm{eff}} = ' num2str(neff_O,'%.1f') '$']);
            plot(axi, ktail(numel(w_S_med)), w_S_med, 'LineStyle','none', 'Marker','s', 'MarkerSize', ceil(0.5*d_.MarkerSize), ...
                'Color', ld_plots.blue1, 'MarkerFaceColor', ld_plots.blue1, 'MarkerEdgeColor', [0 0 0], ...
                'DisplayName', ['$ \mathrm{med}_S \, w_j(s) $, $R_{\mathrm{net}}$, $N_{\mathrm{eff}} = ' num2str(neff_S,'%.1f') '$']);
            set(axi, 'XScale','log', 'YScale','log');
            ylim(axi, [1e-20 2]);
            xlabel(axi, '$ k = C - j + 1 $ (position from the tail)', 'Interpreter','Latex','FontSize',16);
            ylabel(axi, '$ w_j = \gamma_j^2 / \Gamma, \quad \gamma_j = \lambda(s) W^x_j $', 'Interpreter','Latex','FontSize',16);
            title(axi, 'LDTVF: which candidates make the trivial vector field', 'Interpreter','Latex','FontSize',14);
            legend(axi, 'Interpreter','Latex','Location','SouthWest','NumColumns',1,'FontSize',12);

            %% (3) tvf parameters in each right singular basis
            axi = axs(3);
            th_O = mod_.vth_sO(:)/norm(mod_.vth_sO);
            th_S = mod_.vth_RN1_net ./ sqrt(sum(mod_.vth_RN1_net.^2,1));
            for i = 1:nsvd
                V_i = svds_i{i,1}.V;
                if (size(V_i,2) ~= C), continue; end
                E_O = flipud(cumsum(flipud((V_i'*th_O).^2)));
                E_S = median(flipud(cumsum(flipud((V_i'*th_S).^2),1)),2);
                kk = (C:-1:1)'; % number of trailing singular vectors
                plot(axi, kk, E_O, '-', 'Color', cmat(i,:), 'LineWidth', 1.5, 'DisplayName', [svds_i{i,2} ', $\theta^*(s_O)$']);
                plot(axi, kk, E_S, ':', 'Color', cmat(i,:), 'LineWidth', 1.5, 'HandleVisibility','off');
                kap_i = svds_i{i,1}.dim - svds_i{i,1}.r;
                if (kap_i>0)
                    plot(axi, kap_i, E_O(C-kap_i+1), 'LineStyle','none','Marker',svds_i{i,3},'MarkerSize',10, ...
                        'Color',cmat(i,:),'MarkerFaceColor',cmat(i,:),'HandleVisibility','off');
                end
            end
            set(axi, 'XScale','log', 'YScale','linear');
            ylim(axi, [0 1.05]);
            xlabel(axi, '$ k $ (trailing right singular vectors)', 'Interpreter','Latex','FontSize',16);
            ylabel(axi, '$ E(k) = \sum_{i > C-k} ( V_i^T \theta^* )^2 / \| \theta^* \|^2 $', 'Interpreter','Latex','FontSize',16);
            title(axi, 'where the recovered trivial vector field lives in each spectrum', 'Interpreter','Latex','FontSize',14);
            legend(axi, 'Interpreter','Latex','Location','SouthEast','NumColumns',1,'FontSize',12);

            %% caption
            nm = ld_plots.case_name(tru_);
            cap = { ...
                ['\textbf{Singular value views.}~' nm ' ($N = ' num2str(kor) '$, $Q = ' num2str(ndep) '$, $C = ' num2str(C) '$ parameters). ' ...
                 'Each matrix stacks one linear condition on $\theta \in \mathbf{R}^C$ per observation, with $v^{(N)}(s) = \Lambda(s) \theta$: ' ...
                 'ratio conditions $R$ ($v_{u^{(k)}} = u^{(k+1)} v_x$),'], ...
                ['prolongation consistency $D_{\textrm{pr}}$ of the recast variables, the infinitesimal criterion $G = J_{\hat F} \Lambda$, ' ...
                 'commutation with the trivial vector field $B_\tau$ ($[\tau, v] = 0$), and $d^2_x \lambda$ (acting on $v_x$ only).'], ...
                ['\textbf{Left:}~kernel dimension $\kappa(\varepsilon)$ as the threshold $\varepsilon$ on $\sigma_i / \sigma_1$ varies. A jump at the rounding level marks an exact kernel, a plateau a robust kernel dimension, ' ...
                 'and a gradual rise a numerical kernel whose size depends on the threshold.'], ...
                ['The dashed line is the default rank tolerance $\max(m,n)\,\epsilon$; the dotted line is $\dim S = 1 + QN$, the number of independent commuting vector fields a frame on $S$ needs ' ...
                 '(compare the plateaus of $B_\tau$ and $G_{\mathrm{com}}$).'], ...
                ['\textbf{Middle:}~the LDTVF parameter at a point is the weighted average $\theta^*(s) = \sum_j \gamma_j W_j / \Gamma$ of the NSPI-scaled right singular vectors ' ...
                 '$W_j = (\sigma_C/\sigma_j) V_j$, with $\gamma_j = \lambda(s) W^x_j$ (the $x$-speed of candidate $j$) and $\Gamma = \sum_j \gamma_j^2$, so that $\lambda(s) \theta^*_x(s) = 1$.'], ...
                ['Shown against the position $k = C - j + 1$ from the tail of the spectrum: the NSPI diagonal (grey) and the weights $w_j = \gamma_j^2/\Gamma$ (summing to one) at $s_O$ and their median over the observations; ' ...
                 '$N_{\mathrm{eff}} = 1/\sum_j w_j^2$ counts the candidates that are effectively averaged.'], ...
                ['\textbf{Right:}~fraction of $\| \theta^* \|^2$ carried by the $k$ trailing right singular vectors of each matrix (solid: $\theta^*(s_O)$, dotted: median over observations; marker: kernel dimension at the default tolerance). ' ...
                 'On the data, $R$ forces $v = \varphi \tau$ with $\varphi = \lambda \theta_x$,'], ...
                ['and $G$ then holds automatically because $\tau$ is tangent to $S$: curves for $R_{\mathrm{net}}$, $[R_{\mathrm{net}} ; G]$ and $G_{\mathrm{net}}$ reach one inside their kernels. ' ...
                 'Since $[\tau, \varphi \tau] = \tau(\varphi) \, \tau$, $B_\tau \theta = 0$ also needs $\varphi$ to be constant along trajectories,'], ...
                ['which $\theta^*(s_O)$ does not satisfy ($\varphi = 1$ only at $s_O$), and the $d^2_x \lambda$ rows ask $\tau(\tau(\varphi)) = 0$: ' ...
                 'curves involving $B_\tau$ or $d^2_x \lambda$ rise only at large $k$.'] ...
            };
            ld_plots.add_caption(plt,cap,0.26);
        end
        function plt = plot_canonical_views(p_,mod_,d_,tru_)
            %{
                (1) tvf canonical coordinates (xi = x, eta_i) along each observed curve
                (2) leaf space: observations in (eta_1, eta_2[, eta_3])
                (3) first order chart at the origin with the image of the tvf
            %}
            [ndep,kor] = deal(mod_.ndep,mod_.kor);
            nvar_N1 = 1+ndep*kor;
            nobs = size(mod_.Smat,2);
            ncrv = size(mod_.ipts_crv,2);
            fp = mod_.flow_pckg;
            cmat = hsv(ncrv);
            plt = p_.init_tiles_safe(1,3);
            hold(plt.axs,'on');
            box(plt.axs,'on');
            set(plt.axs,'TickLabelInterpreter','Latex','FontSize',16);
            plt.show_toolbar
            axs = plt.axs;
            ms = ceil(0.6*d_.MarkerSize);

            Eta_S = mod_.Jl_N1_svd.Eta_tvf_S; % nobs x (nvar_N1-1)
            neta = size(Eta_S,2);
            Eta_O = mod_.Jl_N1_svd.Eta_tvf_sO;
            xvec = mod_.Smat(1,:);

            %% (1) (xi, eta_1) along curves (left axis), (xi, eta_2) (right axis)
            axi = axs(1);
            yyaxis(axi,'left'); hold(axi,'on');
            for icrv = 1:ncrv
                ii = mod_.ipts_crv(1,icrv):mod_.ipts_crv(2,icrv);
                plot(axi, xvec(ii), Eta_S(ii,1), '-', 'Color', cmat(icrv,:), 'LineWidth', 1, ...
                    'Marker', 'o', 'MarkerSize', ms, 'MarkerFaceColor', cmat(icrv,:), 'MarkerEdgeColor', [0 0 0], ...
                    'HandleVisibility', 'off');
            end
            plot(axi, mod_.s_O(1), Eta_O(1), 'LineStyle','none','Marker','o','MarkerSize',ceil(2*d_.MarkerSize), ...
                'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','$ s_O $');
            plot(axi, nan, nan, '-o', 'Color', [1 1 1], 'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0 0 0], ...
                'DisplayName', '$ \eta_1 $ (left axis, one colour per curve)');
            ylabel(axi, '$ \eta_1 $', 'Interpreter','Latex','FontSize',16);
            if (neta>1)
                yyaxis(axi,'right'); hold(axi,'on');
                for icrv = 1:ncrv
                    ii = mod_.ipts_crv(1,icrv):mod_.ipts_crv(2,icrv);
                    plot(axi, xvec(ii), Eta_S(ii,2), '--', 'Color', cmat(icrv,:), 'LineWidth', 1, ...
                        'Marker', 's', 'MarkerSize', ms, 'MarkerFaceColor', 'none', 'MarkerEdgeColor', cmat(icrv,:), ...
                        'HandleVisibility', 'off');
                end
                plot(axi, nan, nan, '--s', 'Color', [1 1 1], 'DisplayName', '$ \eta_2 $ (right axis)');
                ylabel(axi, '$ \eta_2 $', 'Interpreter','Latex','FontSize',16);
            end
            set(axi.YAxis, 'Color', [0.85 0.85 0.85], 'TickLabelInterpreter', 'latex', 'FontSize', 16);
            yyaxis(axi,'left');
            xlabel(axi, '$ \xi = x $', 'Interpreter','Latex','FontSize',16);
            title(axi, 'trivial vector field canonical coordinates $(\xi, \eta)$', 'Interpreter','Latex','FontSize',14);
            legend(axi, 'Interpreter','Latex','Location','NorthOutside','NumColumns',3,'FontSize',12);

            %% (2) leaf space
            axi = axs(2);
            ms = ceil(1.4*d_.MarkerSize);
            for icrv = 1:ncrv
                ii = mod_.ipts_crv(1,icrv):mod_.ipts_crv(2,icrv);
                if (neta>=3)
                    plot3(axi, Eta_S(ii,1), Eta_S(ii,2), Eta_S(ii,3), 'LineStyle','none', 'Marker','o', 'MarkerSize', ms, ...
                        'MarkerFaceColor', cmat(icrv,:), 'MarkerEdgeColor', [0 0 0], 'HandleVisibility','off');
                elseif (neta==2)
                    plot(axi, Eta_S(ii,1), Eta_S(ii,2), 'LineStyle','none', 'Marker','o', 'MarkerSize', ms, ...
                        'MarkerFaceColor', cmat(icrv,:), 'MarkerEdgeColor', [0 0 0], 'HandleVisibility','off');
                else
                    plot(axi, Eta_S(ii,1), icrv*ones(size(ii)), 'LineStyle','none', 'Marker','o', 'MarkerSize', ms, ...
                        'MarkerFaceColor', cmat(icrv,:), 'MarkerEdgeColor', [0 0 0], 'HandleVisibility','off');
                end
            end
            if (neta>=3)
                plot3(axi, Eta_O(1), Eta_O(2), Eta_O(3), 'LineStyle','none','Marker','o','MarkerSize',ceil(2*d_.MarkerSize), ...
                    'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','$ s_O $');
                zlabel(axi, '$ \eta_3 $', 'Interpreter','Latex','FontSize',16);
                view(axi, ld_plots.view_mat(1,:));
                grid(axi,'on');
            elseif (neta==2)
                plot(axi, Eta_O(1), Eta_O(2), 'LineStyle','none','Marker','o','MarkerSize',ceil(2*d_.MarkerSize), ...
                    'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','$ s_O $');
            end
            xlabel(axi, '$ \eta_1 $', 'Interpreter','Latex','FontSize',16);
            ylabel(axi, '$ \eta_2 $', 'Interpreter','Latex','FontSize',16);
            title(axi, 'leaf space: one point per trajectory', 'Interpreter','Latex','FontSize',14);
            legend(axi, 'Interpreter','Latex','Location','NorthOutside','FontSize',12);

            %% (3) first order chart at the origin
            axi = axs(3);
            ms = ceil(0.6*d_.MarkerSize);
            Zeta_S = fp.theta_f_chart_sO' * (mod_.lvs_N1 - reshape(mod_.lamN1_sO.lrow_vals,[],1)); % nvar_N1 x nobs
            nz = min(3,nvar_N1);
            for icrv = 1:ncrv
                ii = mod_.ipts_crv(1,icrv):mod_.ipts_crv(2,icrv);
                if (nz==3)
                    plot3(axi, Zeta_S(1,ii), Zeta_S(2,ii), Zeta_S(3,ii), '-', 'Color', cmat(icrv,:), 'LineWidth', 0.5, ...
                        'Marker','o','MarkerSize',ms,'MarkerFaceColor',cmat(icrv,:),'MarkerEdgeColor',[0 0 0],'HandleVisibility','off');
                else
                    plot(axi, Zeta_S(1,ii), Zeta_S(2,ii), '-', 'Color', cmat(icrv,:), 'LineWidth', 0.5, ...
                        'Marker','o','MarkerSize',ms,'MarkerFaceColor',cmat(icrv,:),'MarkerEdgeColor',[0 0 0],'HandleVisibility','off');
                end
            end
            tz = fp.Jf_chart_sO' * fp.tN1_O(1:nvar_N1); % image of the tvf at s_O in the chart
            zrng = max(Zeta_S(1:nz,:),[],2) - min(Zeta_S(1:nz,:),[],2);
            zrng(zrng==0) = 1;
            tzn = tz(1:nz)./zrng;
            tzn = 0.35*tzn/norm(tzn).*zrng;
            if (nz==3)
                plot3(axi, 0, 0, 0, 'LineStyle','none','Marker','o','MarkerSize',ceil(2*d_.MarkerSize), ...
                    'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','$ s_O $');
                quiver3(axi, 0, 0, 0, tzn(1), tzn(2), tzn(3), 0, 'Color', ld_plots.orange3, 'LineWidth', 3, 'MaxHeadSize', 0.6, ...
                    'DisplayName', '$ (\nabla \zeta)^T \tau |_{s_O} $');
                zlabel(axi, '$ \zeta_3 $', 'Interpreter','Latex','FontSize',16);
                view(axi, ld_plots.view_mat(1,:));
                grid(axi,'on');
            else
                plot(axi, 0, 0, 'LineStyle','none','Marker','o','MarkerSize',ceil(2*d_.MarkerSize), ...
                    'MarkerFaceColor',[1 1 1],'MarkerEdgeColor',[0 0 0],'DisplayName','$ s_O $');
                quiver(axi, 0, 0, tzn(1), tzn(2), 0, 'Color', ld_plots.orange3, 'LineWidth', 3, 'MaxHeadSize', 0.6, ...
                    'DisplayName', '$ (\nabla \zeta)^T \tau |_{s_O} $');
            end
            xlabel(axi, '$ \zeta_1 $', 'Interpreter','Latex','FontSize',16);
            ylabel(axi, '$ \zeta_2 $', 'Interpreter','Latex','FontSize',16);
            title(axi, 'first order chart at the origin', 'Interpreter','Latex','FontSize',14);
            legend(axi, 'Interpreter','Latex','Location','NorthOutside','NumColumns',2,'FontSize',12);

            %% variation statistics for the caption
            dEta = zeros(size(Eta_S));
            for icrv = 1:ncrv
                ii = mod_.ipts_crv(1,icrv):mod_.ipts_crv(2,icrv);
                dEta(ii,:) = Eta_S(ii,:) - median(Eta_S(ii,:),1);
            end
            r_within = max(abs(dEta),[],1) ./ max(max(Eta_S,[],1)-min(Eta_S,[],1), realmin);
            nm = ld_plots.case_name(tru_);
            cap = { ...
                ['\textbf{Canonical coordinate views.}~' nm ' ($N = ' num2str(kor) '$, $Q = ' num2str(ndep) '$). The solution manifold $S$ has dimension $1+QN = ' num2str(nvar_N1) ...
                 '$ and is foliated by trajectories, the integral curves of the trivial vector field $\tau$.'], ...
                ['\textbf{Left:}~canonical coordinates of $\tau$: $\xi = x$ (so $\tau(\xi) = 1$) and $\eta_i(s) = \lambda_f(s) \Theta^i_\eta$ with $\tau(\eta_i) = d_x \eta_i = 0$, $i = 1, \ldots, QN$. ' ...
                 'Here $\Theta_\eta = Y W_H V_g$: $Y$ spans the non-constant library functions,'], ...
                ['$W_H$ holds the NSPI-scaled right singular vectors of $H_\tau Y$ with $H_\tau = [\, \tau \cdot \nabla \lambda_f \,]_S$ (one row per observation), and $V_g$ keeps the $QN$ combinations whose gradients at $s_O$ are largest and mutually orthogonal.'], ...
                ['Exact invariants are flat lines, one level per curve (colour; solid $\eta_1$ on the left axis, dashed $\eta_2$ on the right). ' ...
                 'Largest variation along a curve relative to the spread across curves, per $\eta_i$: ' ld_plots.num_list(r_within) '.'], ...
                ['\textbf{Middle:}~the leaf space, observations in $(\eta_1, \eta_2' ld_plots.ternary(neta>=3,', \eta_3','') ')$. The space of trajectories has dimension $QN = ' num2str(nvar_N1-1) ...
                 '$ (initial conditions), so each trajectory should collapse to a single point; ' ...
                 'spread within a colour measures the failure of $\tau(\eta) = 0$ (e.g. when the library cannot represent the invariants).'], ...
                ['\textbf{Right:}~the first order chart $\zeta(s) = \Theta_{\mathrm{chart}}^T ( \lambda_f(s) - \lambda_f(s_O) )$, whose gradients at $s_O$ are orthogonal ' ...
                 '($\Theta_{\mathrm{chart}} = D_{J\lambda} V_E$ from the SVD of $E = J_{\lambda_f}(s_O) D_{J\lambda}$), with the image of $\tau$ at $s_O$ (orange arrow).'], ...
                ['This chart is the scaffold for the commuting frame $v_1, \ldots, v_{1+QN}$ and the canonical coordinates $\xi_i$ with $v_i(\xi_j) = \delta_{ij}$ built next; ' ...
                 ld_plots.ternary(nvar_N1>3, ['the first three of its ' num2str(nvar_N1) ' coordinates are shown.'], ['all ' num2str(nvar_N1) ' of its coordinates are shown.'])] ...
            };
            ld_plots.add_caption(plt,cap,0.21);
        end
        function add_caption(plt_,lines_,frac_)
            % caption in the south of the figure; tiles are moved above it
            % one textbox per line : the latex interpreter rejects long strings as a whole
            if (nargin<3), frac_ = 0.2; end
            if (ischar(lines_)), lines_ = {lines_}; end
            plt_.tile.Units = 'normalized';
            plt_.tile.OuterPosition = [0 frac_ 1 1-frac_];
            nl = numel(lines_);
            dh = (frac_-0.01)/nl;
            for il = 1:nl
                annotation(plt_.fig, 'textbox', [0.01, frac_-0.005-il*dh, 0.98, dh], ...
                    'String', lines_{il}, ...
                    'Interpreter', 'latex', ...
                    'FontSize', 15, ...
                    'Color', [0.92 0.92 0.92], ...
                    'EdgeColor', 'none', ...
                    'FitBoxToText', 'off', ...
                    'Margin', 1, ...
                    'VerticalAlignment', 'middle', ...
                    'HorizontalAlignment', 'left');
            end
        end
        function str_out = case_name(tru_)
            if ((nargin==1) && ~isempty(tru_) && isfield(tru_,'name'))
                str_out = strrep(tru_.name,'_',' ');
            else
                str_out = 'Observed system';
            end
        end
        function str_out = num_list(v_)
            c = cell(1,numel(v_));
            for i = 1:numel(v_)
                if (v_(i)==0), c{i} = '$0$'; continue; end
                ex = floor(log10(abs(v_(i))));
                mn = v_(i)/10^ex;
                c{i} = ['$' num2str(mn,'%.1f') ' \times 10^{' num2str(ex) '}$'];
            end
            str_out = strjoin(c, ', ');
        end
        function out = ternary(c_,a_,b_)
            if (c_), out = a_; else, out = b_; end
        end
        function plot_labelled_svds(axi_,svds_i_,leg_loc_,nrm_flg_)
            % svds_i_ : n x 3 cell, { Asvd_package struct , label (open latex) , marker }; empty structs skipped
            if (nargin<4), nrm_flg_ = false; end
            if (nrm_flg_)
                s_plt = @(s_) s_/(s_(1));
            else
                s_plt = @(s_) s_;
            end
            rlbl = @(s_) [ ', \rho=' num2str(s_.r) '/' num2str(s_.dim) ];
            nlbl = @(s_) [ ', \| \cdot \|_* =' num2str(sum(s_.s/s_.s(1)),'%.1f') '/' num2str(s_.dim) ];
            keep = ~cellfun(@isempty, svds_i_(:,1));
            svds_i_ = svds_i_(keep,:);
            nsvd = size(svds_i_,1);
            cmat = hsv(nsvd);
            leg_i = gobjects(nsvd,1);
            for i = 1:nsvd
                svd_i = svds_i_{i,1};
                leg_i(i) = plot(axi_, ...
                    1:length(svd_i.s), s_plt(svd_i.s), ...
                    'LineStyle', ':', ...
                    'LineWidth', 0.5, ...
                    'Color', cmat(i,:), ...
                    'Marker', svds_i_{i,3}, ...
                    'MarkerSize', 6, ...
                    'MarkerFaceColor', cmat(i,:), ...
                    'MarkerEdgeColor', cmat(i,:), ...
                    'DisplayName', [ svds_i_{i,2} rlbl(svd_i) nlbl(svd_i) '$'] ...
                );
            end
            set(axi_, ...
                'XScale', 'log', ...
                'YScale', 'log' );
            xlabel(axi_, '$$ i $$', 'Interpreter','Latex','FontSize',16);
            ylabel(axi_, '$ \sigma_i $', 'Interpreter','Latex','FontSize',16);
            legend(axi_, leg_i,'Location', leg_loc_, 'Interpreter', 'Latex', 'NumColumns',1,'FontSize',14);
        end
        function leg_out = plot_tvector(axi_,sx_,su_,vx_,vu_,clr_,LS_,mrkr_,name_)
            lw_def = 1.5; ms_def = 3;
            if (nargin==9)
                handle_vis_ = 'on';
                leg_name_ = name_;
            else
                handle_vis_ = 'off';
                leg_name_ = '';
            end
            leg_out = plot(axi_, ...
                [sx_ , sx_+vx_], [su_ , su_+vu_], ...
                'LineStyle', LS_, ...
                'LineWidth', lw_def, ...
                'Color', clr_, ...
                'Marker', mrkr_, ...
                'MarkerSize', ms_def, ...
                'MarkerFaceColor', clr_, ...
                'MarkerEdgeColor', clr_, ...
                'HandleVisibility',handle_vis_, ...
                'DisplayName', leg_name_ ...
            );
        end
        function leg_out = plot2D(axi_,x_,y_,LS_,clr_,mrkr_,MS_,name_)
            if (nargin==8)
                handle_vis_ = 'on';
                leg_name_ = name_;
            else
                handle_vis_ = 'off';
                leg_name_ = '';
            end
            leg_out = plot(axi_, ...
            x_, y_, ...
            'LineStyle', LS_, ...
            'LineWidth', 0.5, ...
            'Color', clr_, ...
            'Marker', mrkr_, ...
            'MarkerSize', MS_, ...
            'MarkerFaceColor', clr_, ...
            'MarkerEdgeColor', clr_, ...
            'HandleVisibility',handle_vis_, ...
            'DisplayName', leg_name_ ...
            );
        end
        function str_out = dkxui_str(k_,i_)
            if (k_==0)
                str_out = ['u_{' num2str(i_) '}'];
            else
                str_out = ['d^{' num2str(k_) '}_x u_{' num2str(i_) '}'];
            end
        end
        function str_out = jet_coord_str(j_,ndep_)
            % name of the j'th coordinate of (x, u, d_x u, ...)
            if (j_==1)
                str_out = 'x';
            else
                k = floor((j_-2)/ndep_);
                i = j_-1-k*ndep_;
                str_out = ld_plots.dkxui_str(k,i);
            end
        end

        function [plt,pspc,leg_out] = plot_Sobs(p_,S_,d_)
            plt = p_;

            pspc = ld_plots.verify_plotspecs(d_);

            eor = d_.eor;
            ndep = d_.ndep;
            ndim = 1+ndep*(eor+1);

            if (isempty(plt.axs))
                if (ndim==3)
                    plt = plt.init_tiles_safe(1,3);
                else
                    plt = plt.init_tiles_safe(ndep,eor+1);
                end
            end
            hold(plt.axs, 'on');
            box(plt.axs,'on');
            axs = plt.axs;
            axs_mat = plt.axs_mat;
            if (eor==0) % canonical coordinate plot
                % xlabel(axs(1:ndep), '$$ x $$', 'Interpreter','Latex','FontSize',16);
                xlabel(axs(1:ndep), '$$ \xi_1 $$', 'Interpreter','Latex','FontSize',16);
                yname = @(i_,k_) ['$$ \xi_' num2str(i_+1) '$$'];
                xname_3D = '$$ \xi_1 $$';
                yname_3D = '$$ \xi_2 $$';
                zname_3D = '$$ \xi_3 $$';
            else
                axs_set = axs_mat(:,1:(eor+1));
                set(axs_set, ...
                    'YScale', 'linear',  ...
                    'XScale', 'linear',  ...
                    'TickLabelInterpreter','Latex', ...
                    'FontSize',16 );
                xlabel(axs_set, '$$ x $$', 'Interpreter','Latex','FontSize',16);
                yname = @(i_,k_) ['$$ d_x^' num2str(k_) 'u_' num2str(i_)  '$$'];
                xname_3D = '$$ x $$';
                yname_3D = '$$ u $$';
                zname_3D = '$$ d_x u $$';
            end

            if (ndim==3)
                axik = @(i_,k_) axs(max([i_,k_]));
            else
                if ((size(axs_mat,1)==1)||(size(axs_mat,2)==1))
                    axik = @(i_,k_) axs(max([i_,k_]));
                else
                    axik = @(i_,k_) axs_mat(i_,k_);
                end
            end

            if (iscell(S_))
                Smat = ldaux.Scell_2_Smat(S_,ndim);
            elseif ( length(size(S_)) == 2 )
                Smat = S_;
            else
                Smat = reshape( S_, ndim, [] );
            end

            xvec = Smat(1,:);
            utns = reshape(Smat(2:end,:),ndep,eor+1,[]);

            ileg = 1;
            for k = 1:(eor+1)
                for i = 1:ndep
                    leg_out(ileg) = plot( axik(i,k), ...
                    xvec, reshape(utns(i,k,:),size(xvec)), ...
                    'LineStyle', 'none', ...
                    'LineWidth', 0.5, ...
                    'Color', pspc.Color, ...
                    'Marker', pspc.Marker, ...
                    'MarkerSize', pspc.MarkerSize, ...
                    'MarkerFaceColor', pspc.Color, ...
                    'MarkerEdgeColor', [0 0 0] ...
                    );
                    ylabel(axik(i,k), yname(i,k-1), ...
                     'Interpreter','Latex','FontSize',16);
                     ileg = ileg + 1;
                end
            end

            %% if eor=ndep=1, plot 3D jetspace surface
            if (ndim==3)
                plot3( axs(3), xvec, Smat(2,:), Smat(3,:) , ...
                    'LineStyle', 'none', ...
                    'LineWidth', 0.5, ...
                    'Color', pspc.Color, ...
                    'Marker', pspc.Marker, ...
                    'MarkerSize', pspc.MarkerSize, ...
                    'MarkerFaceColor', pspc.Color, ...
                    'MarkerEdgeColor', [0 0 0] ...
                    );
                xlabel(axs(3), xname_3D, 'Interpreter','Latex','FontSize',16);
                ylabel(axs(3), yname_3D, 'Interpreter','Latex','FontSize',16);
                zlabel(axs(3), zname_3D, 'Interpreter','Latex','FontSize',16);
                view(axs(3), ld_plots.view_mat(6, :));
            end

            if ( isfield(d_,'LineStyle') )
                if ( ~strcmp( d_.LineStyle , 'none' ) )

                    if (iscell(S_))
                        ncrv = length(S_);
                        Scell = S_;
                    elseif ( length(size(S_)) == 2 )
                        ncrv = 1;
                        Scell = cell([1,1]);
                        Scell{1} = S_;
                    else
                        ncrv = size(S_,3);
                        Scell = cell([ncrv,1]);
                        for j = 1:ncrv
                            Scell{j} = S_(:,:,j);
                        end
                    end
                    iv = 2;
                    for k = 1:(eor+1)
                        for i = 1:ndep
                            for j = 1:ncrv
                                plot(axik(i,k), ...
                                Scell{j}(1,:), Scell{j}(iv,:), ...
                                'LineStyle', d_.LineStyle, ...
                                'LineWidth', 0.5, ...
                                'Color', pspc.Color, ...
                                'Marker', 'none' ...
                                );
                            end
                            iv = iv+1;
                        end
                    end
                    if (ndim==3)
                        for j = 1:ncrv
                            plot3( axs(3), ...
                            Scell{j}(1,:), Scell{j}(2,:), Scell{j}(3,:), ...
                            'LineStyle', d_.LineStyle, ...
                            'LineWidth', 0.5, ...
                            'Color', pspc.Color, ...
                            'Marker', 'none' ...
                            );
                        end
                    end
                end
            end
        end

        %% true plotting utilities

        function spc_out = verify_plotspecs(spc_)
            spc_out = spc_;

            if (~isfield(spc_out,'Color'))
                spc_out.Color = [0 0 0];
            end
            if (~isfield(spc_out,'Marker'))
                spc_out.Marker = 'o';
            end
            if (~isfield(spc_out,'MarkerSize'))
                spc_out.MarkerSize = 8;
            end
            if (~isfield(spc_out,'LineStyle'))
                spc_out.LineStyle = '-';
            end

        end

        function dim_out = near_squaredim(num_)

            root_floor0 = floor(sqrt(double(num_)));
            root_floor = root_floor0;

            while ( rem(num_,root_floor) ~= 0 )

                root_floor = root_floor - 1;

                if (root_floor==1)
                    break;
                end
            end

            if (root_floor==1)
                dim_out = [root_floor0+1,root_floor0+1];
            else
                dim_alt = num_/root_floor;
                dims = [root_floor dim_alt];
                dim_out = [min(dims) max(dims)];
            end
        end
        function set_containing_cscale_lims(axs_)
            axs = axs_(:);
            naxes = length(axs);
            cslim_mat = nan(naxes,2);
            for i = 1:naxes
                cslim_mat(i,:) = clim(axs(i));
            end

            clim_set = [min(cslim_mat(:,1)),max(cslim_mat(:,2))];

            for i = 1:naxes
                clim(axs(i),clim_set);
            end

        end
        function set_containing_axis_lims(axs_)
            axs = axs_(:);
            naxes = length(axs);
            axlim_tns = nan( 2, size( axis(axs(1)),2)/2, naxes );
            for i = 1:naxes
                axlim_tns(:,:,i) = reshape(axis(axs(i)),2,[]);
            end

            min_axlw = reshape(min(axlim_tns(1,:,:),[],3),1,[]);
            max_axhi = reshape(max(axlim_tns(2,:,:),[],3),1,[]);

            axlim_cnt = reshape([min_axlw;max_axhi],1,[]);

            for i = 1:naxes
                axis(axs(i), axlim_cnt);
            end

        end
        function specs_out = make_default_plot_specs()
            specs_out = struct( 'lspec', '-', ...
                                'mspec', 'none', ...
                                'ms', 1, ...
                                'lw', 0.5, ...
                                'color', [0 0 0]);
        end
        function struct_out = make_posdim_plot_specs(name_in_, pos_in_)
            struct_out = {'Name', name_in_; 'Renderer', 'painters'; 'Position', pos_in_;};
        end

        %% meta
        function obj_out = set_screen_posdim(obj,grid_dim_,plot_dim_,origin_tile_,screen_)
            if (nargin==2)
                posdim_use = grid_dim_;
                obj_out = obj;
                obj_out.fig = figure( ...
                'Name',obj.name, ...
                'WindowStyle','normal', ...
                'MenuBar', 'none', ...
                'ToolBar', 'none', ...
                'Theme', 'dark', ...
                'Position', grid_dim_ ...
                );
            else
                if (nargin==5)
                    grid_dim = grid_dim_;
                    plot_dim = plot_dim_;
                    origin_tile = origin_tile_;
                    screen = screen_;
                else (nargin == 4)
                    grid_dim = grid_dim_;
                    plot_dim = plot_dim_;
                    origin_tile = origin_tile_;
                    screen = 1;
                end

                sys_screens = ld_plots.get_sys_screens();

                if (screen>size(sys_screens,1))
                    screen_i = sys_screens(1,:); % default to screen 1
                else
                    screen_i = sys_screens(screen,:);
                end

                o_screen_i = screen_i(1:2); d_screen_i = screen_i(3:4)-1;
                dels_grid_i = (d_screen_i)./[grid_dim(2) grid_dim(1)];
                dels_plot_i = dels_grid_i.*[plot_dim(2) plot_dim(1)];

                plt_lpos = floor( o_screen_i(1) + dels_grid_i(1)*( origin_tile(2)-1 ) );
                plt_bpos = floor( o_screen_i(2) + dels_grid_i(2)*( grid_dim(1) - origin_tile(1) ) );
                plt_wlen = floor(dels_plot_i(1));
                plt_hlen = floor(dels_plot_i(2));

                pos_set = [plt_lpos plt_bpos plt_wlen plt_hlen];

                fig_out = figure( ...
                'Name',obj.name, ...
                'WindowStyle','normal', ...
                'MenuBar', 'none', ...
                'ToolBar', 'none', ...
                'Theme', 'dark', ...
                'Units', 'pixels', ...
                'AutoResizeChildren', 'on' ...
                );
                set(fig_out,'OuterPosition',pos_set);
                obj_out = obj;
                obj_out.fig = fig_out;
            end
        end

        function sys_screens_out = get_sys_screens()
            sys_screens_out = get(groot,'MonitorPositions');
            if (~ismac) % works fine if osx
                arch = getenv('ARCH');
                [istart,iend] = regexp(arch,'mac');
                if ( (length(istart)*length(iend)) == 0 ) % works fine if osx
                    [istart,iend] = regexp(arch,'win'); % assume works fine if windows
                    if ( (length(istart)*length(iend)) == 0 ) % assume linux
                        % ScreenPixelsPerInch = java.awt.Toolkit.getDefaultToolkit().getScreenResolution()
                        ScreenDevices = java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment().getScreenDevices();
                        MainScreen = java.awt.GraphicsEnvironment.getLocalGraphicsEnvironment().getDefaultScreenDevice().getScreen()+1;
                        MainBounds = ScreenDevices(MainScreen).getDefaultConfiguration().getBounds();
                        MonitorPositions = zeros(numel(ScreenDevices),4);
                        for n = 1:numel(ScreenDevices)
                            Bounds = ScreenDevices(n).getDefaultConfiguration().getBounds();
                            MonitorPositions(n,:) = [Bounds.getLocation().getX() + 1,-Bounds.getLocation().getY() + 1 - Bounds.getHeight() + MainBounds.getHeight(),Bounds.getWidth(),Bounds.getHeight()];
                        end
                        sys_screens_out = MonitorPositions;
                    end
                end
            end
        end
    end
end
