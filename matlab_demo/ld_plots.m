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
