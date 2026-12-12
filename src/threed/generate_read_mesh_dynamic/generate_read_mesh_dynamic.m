%#ok<*AGROW>


% output include file
filename = 'debug.inc';


% our launch possibilities
system_name        = {'NS'}; %, 'RANSSA'};%, 'RANSSAneg'};%, 'NS'};
nondimensional     = {'true'}; %{'true', 'false'};
DG_method          = {'standard', 'splitform'}; %{'standard', 'splitform', 'overintegration'};
gradient_method    = {'BR1', 'IP', 'BR2'}; %{'BR1', 'IP', 'BR2'};
splitform_method   = {'Pirozzoli', 'Chandrasekar'}; %{'Pirozzoli', 'Chandrasekar', 'Ducros', 'Morinishi', 'Kennedy_Gruber', 'stdDG', 'entropy_conserving'};
Riemann_formula    = {'standard_Roe', 'matrix_dissipation', 'Lax_Friedrichs'}; %{'exact', 'standard_Roe', 'low_dissipation_Roe', 'matrix_dissipation', 'viscous_Navier_Stokes', 'central', 'Lax_Friedrichs', 'Roe_Pike', 'Roe', 'Rusanov'};
thermo_type        = {'ideal_gas'};
viscosity_law_type = {'Sutherland'}; %{'Sutherland', 'constant'};
use_SA_IMEX_method = {'false'};%{'true', 'false'}
use_p_multigrid    = {'false', 'true'};

system_name        = {'RANSSAneg'}; %, 'RANSSA'};%, 'RANSSAneg'};%, 'NS'};
nondimensional     = {'true'}; %{'true', 'false'};
DG_method          = {'splitform'}; %{'standard', 'splitform', 'overintegration'};
gradient_method    = {'BR1', 'IP', 'BR2'};
splitform_method   = {'Pirozzoli', 'Chandrasekar',}; %{'Pirozzoli', 'Chandrasekar', 'Ducros', 'Morinishi', 'Kennedy_Gruber', 'stdDG', 'entropy_conserving'};
Riemann_formula    = {'Lax_Friedrichs', 'matrix_dissipation'}; %{'exact', 'standard_Roe', 'low_dissipation_Roe', 'matrix_dissipation', 'viscous_Navier_Stokes', 'central', 'Lax_Friedrichs', 'Roe_Pike', 'Roe', 'Rusanov'};
thermo_type        = {'ideal_gas'};
viscosity_law_type = {'Sutherland'}; %{'Sutherland', 'constant'};
use_SA_IMEX_method = {'false'};%{'true', 'false'}
use_p_multigrid    = {'false', 'true'};



% write super string
onetab = '    ';
str    = [];
first  = true;
total_instantiations = 0;
for s = system_name(:)'
    
    switch s{:}
        case 'NS'
            statename = 'compressible_Navier_Stokes::State';
            sa_neg    = 'false';
            
        case {'RANSSA', 'RANSSAneg'}
            statename = 'compressible_RANS::SA_state';
            
            if strcmp(s{:}, 'RANSSAneg')
                sa_neg = 'true';
            else
                sa_neg = 'false';
            end
    end
    
    for nd = nondimensional(:)'
        for dg = DG_method(:)'
            for gr = gradient_method(:)'
                
                nsplit = 1;
                for spl = splitform_method(:)'
                    
                    % standard DG does not know about splitform methods
                    % other than stdDG
                    if (nsplit > 1) && ~strcmp(dg{:}, 'splitform')
                        continue
                    elseif ~strcmp(dg{:}, 'splitform')
                        splm = {'stdDG'};
                    else
                        splm = spl;
                    end
                    nsplit = nsplit + 1;
                    
                    
                    for rs = Riemann_formula(:)'
                        for therm = thermo_type(:)'
                            for vlaw = viscosity_law_type(:)'
                                for imex = use_SA_IMEX_method(:)'
                                    for pmg = use_p_multigrid(:)'
                                        
                                        % NS does not know about IMEX things
                                        if strcmp(imex{:}, 'true') && strcmp(s{:}, 'NS')
                                            continue
                                        end
                                        
                                        
                                        % if line
                                        if_line = 'if (';
                                        if_line = [if_line, 'system_name == \"', s{:}, '\"'];
                                        if_line = [if_line, ' && nondimensional == ', nd{:}];
                                        if_line = [if_line, ' && chosen_DG_method == DG_method::', dg{:}];
                                        if_line = [if_line, ' && chosen_gradient_method == gradient_method::', gr{:}];
                                        if_line = [if_line, ' && chosen_Riemann_formula == Riemann_formula::', rs{:}];
                                        if_line = [if_line, ' && thermo_type_name == \"', therm{:}, '\"'];
                                        if_line = [if_line, ' && viscosity_law_type_name == \"', vlaw{:}, '\"'];
                                        if strcmp(dg{:}, 'splitform')
                                            if_line = [if_line, ' && chosen_splitform_method == splitform_method::', splm{:}];
                                        end
                                        if ~strcmp(s{:}, 'NS')
                                            if_line = [if_line, ' && uses_SA_IMEX_method == ', imex{:}];
                                        end
                                        if_line = [if_line, ' && uses_p_multigrid == ', pmg{:}];
                                        if_line = [if_line, ')'];
                                        
                                        
                                        % dynlaunch line
                                        dynlaunch_line = 'auto mesh = read_mesh<';
                                        dynlaunch_line = [dynlaunch_line, statename];
                                        dynlaunch_line = [dynlaunch_line, ', ', nd{:}];
                                        dynlaunch_line = [dynlaunch_line, ', DG_method::', dg{:}];
                                        dynlaunch_line = [dynlaunch_line, ', gradient_method::', gr{:}];
                                        dynlaunch_line = [dynlaunch_line, ', splitform_method::', splm{:}];
                                        dynlaunch_line = [dynlaunch_line, ', Riemann_formula::', rs{:}];
                                        dynlaunch_line = [dynlaunch_line, ', ', first_letter_toupper(therm{:}), '_thermo', '<', first_letter_toupper(vlaw{:}), '_viscosity_law, ', nd{:}, '>'];
                                        dynlaunch_line = [dynlaunch_line, ', ', imex{:}];
                                        dynlaunch_line = [dynlaunch_line, ', ', sa_neg];
                                        dynlaunch_line = [dynlaunch_line, ', ', pmg{:}];
                                        
                                        dynlaunch_line = [dynlaunch_line, '>(pf);\n'];
                                        dynlaunch_line = [dynlaunch_line, onetab, 'return launch(mesh, pf);'];
                                        
                                        str = [str, if_line, ' {\n', onetab, dynlaunch_line, '\n}\n'];
                                        
                                        total_instantiations = total_instantiations + 1;
                                        
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end



% our total possibilities
total_instantiations %#ok<NOPTS>


% opening comment
cstr = '//\n';
cstr = [cstr, '// Launch include file, generated with Matlab\n'];
cstr = [cstr, '//   * total instantiations of read_mesh: ', num2str(total_instantiations), '\n'];
cstr = append_cell_comment(cstr, '//   * system_name: ', system_name);
cstr = append_cell_comment(cstr, '//   * nondimensional: ', nondimensional);
cstr = append_cell_comment(cstr, '//   * DG_method: ', DG_method);
cstr = append_cell_comment(cstr, '//   * gradient_method: ', gradient_method);
cstr = append_cell_comment(cstr, '//   * splitform_method: ', splitform_method);
cstr = append_cell_comment(cstr, '//   * Riemann_formula: ', Riemann_formula);
cstr = append_cell_comment(cstr, '//   * thermo_type: ', thermo_type);
cstr = append_cell_comment(cstr, '//   * viscosity_law_type: ', viscosity_law_type);
cstr = append_cell_comment(cstr, '//   * use_SA_IMEX_method: ', use_SA_IMEX_method);
cstr = append_cell_comment(cstr, '//   * use_p_multigrid: ', use_p_multigrid);
cstr = [cstr, '//\n'];
cstr = [cstr, '\n'];

% write to file
str = [cstr, str];
fid = fopen(filename, 'w');
fprintf(fid, '%s\n', sprintf(str, '%s'));
fclose(fid);


function Str = first_letter_toupper(str)
Str = [upper(str(1)), str(2:end)];
end

function str = append_cell_comment(str, title, c)

if numel(c) > 1
    str = [str, title, '{ ', c{1}, sprintf(', %s', c{2:end}), ' }\n'];
    
elseif numel(c) == 1
    str = [str, title, '{ ', c{1}, ' }\n'];
    
end

end




