writefiles = false;

% Vector4d
rownames                       = {'m'; 'x'; 'y'; 'z'};
ncols                          = 1;
[decl_Vector4d, impl_Vector4d] = algebra_class_writer(rownames, ncols, writefiles);

% Matrix4x3
ncols                            = 3;
[decl_Matrix4x3, impl_Matrix4x3] = algebra_class_writer(rownames, ncols, writefiles);

% Vector5d
rownames                       = {'r'; 'm'; 'x'; 'y'; 'z'};
ncols                          = 1;
[decl_Vector5d, impl_Vector5d] = algebra_class_writer(rownames, ncols, writefiles);

% Matrix5x3
ncols                            = 3;
[decl_Matrix5x3, impl_Matrix5x3] = algebra_class_writer(rownames, ncols, writefiles);

% Vector6d
rownames                       = {'q'; 'r'; 'm'; 'x'; 'y'; 'z'};
ncols                          = 1;
[decl_Vector6d, impl_Vector6d] = algebra_class_writer(rownames, ncols, writefiles);

% Matrix6x3
ncols                            = 3;
[decl_Matrix6x3, impl_Matrix6x3] = algebra_class_writer(rownames, ncols, writefiles);

% Vector7d
rownames                       = {'p'; 'q'; 'r'; 'm'; 'x'; 'y'; 'z'};
ncols                          = 1;
[decl_Vector7d, impl_Vector7d] = algebra_class_writer(rownames, ncols, writefiles);

% Matrix7x3
ncols                            = 3;
[decl_Matrix7x3, impl_Matrix7x3] = algebra_class_writer(rownames, ncols, writefiles);


% algebra.h
fid         = fopen('append2algebra_h.txt', 'wt');
fprintf(fid, '%s\n', [decl_Vector4d, newline(), ...
                      decl_Matrix4x3, newline(), ...
                      decl_Vector5d, newline(), ...
                      decl_Matrix5x3, newline(), ...
                      decl_Vector6d, newline(), ...
                      decl_Matrix6x3, newline(), ...
                      decl_Vector7d, newline(), ...
                      decl_Matrix7x3, newline()]);
fclose(fid);


% algebra_impl.h
fid         = fopen('append2algebra_impl_h.txt', 'wt');
fprintf(fid, '%s\n', [minicomment('Vector4d'), impl_Vector4d, newline(), ...
                      minicomment('Matrix4x3'), impl_Matrix4x3, newline(), ...    
                      minicomment('Vector5d'), impl_Vector5d, newline(), ...
                      minicomment('Matrix5x3'), impl_Matrix5x3, newline(), ...
                      minicomment('Vector6d'), impl_Vector6d, newline(), ...
                      minicomment('Matrix6x3'), impl_Matrix6x3, newline(), ...
                      minicomment('Vector7d'), impl_Vector7d, newline(), ...
                      minicomment('Matrix7x3'), impl_Matrix7x3, newline()]);
fclose(fid);


function str = minicomment(name)
onetab = '    ';
str = sprintf([onetab, '//\n', onetab, '// ', name, ' impl\n', onetab, '//\n\n'], '%s\n');
end


