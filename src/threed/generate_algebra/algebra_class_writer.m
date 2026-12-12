function [str_decl, str_impl] = algebra_class_writer(rownames, ncols, writefiles)
%
% Generates a declaration file and an implementation file for a new
% naiveDG algebra struct. The contents of the declaration file should
% be appended to the file naiveDG/src/threed/algebra.h. The contents
% of the implementation file should be appended to the file
% naiveDG/src/threed/algebra_impl.h.
%
% There are various reasons to use these classes instead of templates...
% let's say I think I know what I'm doing
%

if numel(rownames) ~= numel(unique(rownames))
    error('row names must be unique');
end

onetab    = '    ';
str       = 'struct ';
is_vector = ncols == 1;
is_matrix = ~is_vector;


% sizes
N  = numel(rownames);
Ns = num2str(N);
M  = ncols;
Ms = num2str(M);
L  = N * M;
Ls = num2str(L);

if is_vector
    name = ['Vector', Ns, 'd'];
else
    name = ['Matrix', Ns, 'x', Ms];
end


% Vector3d and Matrix3x3 are special, due to their geometric signinficance,
% % so they shouldn't be generated using this script
if (N == 3) && ((M == 1) || (M == 3))
    error('Vector3d and Matrix3x3 should not be generated like this!')
end


% base type
base_type = ['std::array<scalar, ', Ls, '>'];

[str_decl, str_impl] = writestrings();


    function [str_final_decl, str_final_impl] = writestrings()
        %
        % Declaration file
        %
       
        if is_vector
            % member names
            membernames = rownames;
            
            
            % ctor args
            ctor_args = '(';
            for r = 1:N - 1
                ctor_args = [ctor_args, 'scalar ', membernames{r}, ', ']; %#ok<AGROW>
            end
            ctor_args = [ctor_args, 'scalar ', membernames{end}, ')'];
            
            
            % header comment
            Vs = '[';
            for r = 1:N - 1
                Vs = [Vs, membernames{r}, '; ']; %#ok<AGROW>
            end
            Vs = [Vs, membernames{end}, ']'];
            
            header_comment = ['// ', Ns, '-D vector and its algebra: ', Vs, '.\n'];
            
        else
            % member names
            membernames = cell(L, 1);
            l = 1;
            for c = 1:ncols
                for rn = rownames(:)'
                    membernames{l} = [rn{:}, num2str(c)];
                    l = l + 1;
                end
            end
            
            
            % ctor args
            ctor_args = '(';
            for r = 1:N
                if r ~= 1
                    ctor_args = [ctor_args, onetab, repmat(' ', 1, numel(name) + 1)]; %#ok<AGROW>
                end
                
                for c = 1:M - 1
                    i = r + N * (c - 1);
                    ctor_args = [ctor_args, 'scalar ', membernames{i}, ', ']; %#ok<AGROW>
                end
                
                if r ~= N
                    i = r + N * (M - 1);
                    ctor_args = [ctor_args, 'scalar ', membernames{i}, ',\n']; %#ok<AGROW>
                else
                    i = N + N * (M - 1);
                    ctor_args =  [ctor_args, 'scalar ', membernames{i}, ')']; %#ok<AGROW>
                end
                
            end
            
            
            % header comment
            header_comment = ['// ', Ns, ' x ', Ms, ' matrix and its algebra: ['];
            firstsize = numel(header_comment) - 2;
            for r = 1:N
                if r ~= 1
                    header_comment = [header_comment, onetab, '//', repmat(' ', 1, firstsize)]; %#ok<AGROW>
                end
                
                for c = 1:M - 1
                    i = r + N * (c - 1);
                    header_comment = [header_comment, membernames{i}, ', ']; %#ok<AGROW>
                end
                
                if r ~= N
                    i = r + N * (M - 1);
                    header_comment = [header_comment, membernames{i}, '; ...\n']; %#ok<AGROW>
                else
                    i = N + N * (M - 1);
                    header_comment = [header_comment, membernames{i}, ']\n']; %#ok<AGROW>
                end
                
            end
            
        end
        
        
        % opening & header comment
        str = [str, name, ' : ', base_type, '\n'];
        str = [str, '{\n'];
        str = [str, onetab, '//\n'];
        str = [str, onetab, header_comment];
        str = [str, onetab, '//\n'];
        str = [str, '\n'];
        
        
        % types & static data members
        str = [str, onetab, 'using base_type = ', base_type, ';\n'];
        str = [str, '\n'];
        str = [str, onetab, 'static constexpr std::size_t size = std::tuple_size<base_type>::value;\n'];
        str = [str, '\n'];
        str = [str, '\n'];
        
        
        % ctors
        str = [str, onetab, 'constexpr ', name, '();\n'];
        str = [str, onetab, 'constexpr ',name, ctor_args, ';\n'];
        str = [str, onetab, 'constexpr explicit ', name, '(scalar val);\n'];
        str = [str, onetab, 'constexpr_ explicit ', name, '(const base_type &arr);\n'];
        if (N > 5)
            % we add extra ctors to construct from a Vector5d/Matrix5xM,
            % since our basic equations are five (compressible Navier Stokes)
            if is_matrix
                idx = strfind(ctor_args, '\n');
                ctor_args_reduced = ctor_args(idx(5) + 2:end);
                str = [str, onetab, 'constexpr ', name, '(const Matrix5x', Ms,' &m,\n', ctor_args_reduced, ';\n'];
                str = [str, onetab, 'constexpr ', name, '(const Matrix5x', Ms,' &m);\n']; % fills the 5 first rows, leaves the rest = 0.
                
            else
                idx = strfind(ctor_args, 'scalar');
                ctor_args_reduced = ctor_args(idx(6):end);
                str = [str, onetab, 'constexpr ', name, '(const Vector5d &v, ', ctor_args_reduced, ';\n'];
                str = [str, onetab, 'constexpr ', name, '(const Vector5d &v);\n']; % fills the 5 elements, leaves the rest = 0.
                
            end
            
        end
        str = [str, '\n'];
        
        
        % const accessors
        for l = 1:L
            str = [str, onetab, 'constexpr const scalar& ', membernames{l}, '() const { return (*this)[', num2str(l - 1), ']; }\n']; %#ok<AGROW>
            
            if mod(l, N) == 0
                str = [str, '\n']; %#ok<AGROW>
            end
        end
        
        for l = 1:L
            str = [str, onetab, 'constexpr_ scalar& ', membernames{l}, '() { return (*this)[', num2str(l - 1), ']; }\n']; %#ok<AGROW>
            
            if mod(l, N) == 0
                str = [str, '\n']; %#ok<AGROW>
            end
        end
                
        % member functions
        if is_vector
            str = [str, onetab, 'constexpr_ ', name, '& normalize();\n'];
            str = [str, onetab, 'constexpr_ ', name, '& norm(scalar val);\n'];
            str = [str, '\n'];
            
            str = [str, onetab, 'constexpr_ scalar norm() const;\n'];
            str = [str, onetab, 'constexpr_ scalar safe_norm(scalar tol = eps) const;\n'];
            str = [str, '\n'];
            
        end
        
        str = [str, onetab, 'static constexpr ', name, ' zeros();\n'];
        str = [str, onetab, 'static constexpr ', name, ' ones();\n'];
        str = [str, '\n'];
        
        
        % matrix access (only if is_matrix)
        if is_matrix
% safe access (throws on error)
%             str = [str, onetab, 'const scalar& operator()(std::size_t i, std::size_t j) const noexcept(false);\n'];
%             str = [str, onetab, 'scalar& operator()(std::size_t i, std::size_t j) noexcept(false);\n'];

% unsafe access (faster)
            str = [str, onetab, 'constexpr pure_function const scalar& operator()(std::size_t i, std::size_t j) const;\n'];
            str = [str, onetab, 'constexpr_ pure_function scalar& operator()(std::size_t i, std::size_t j);\n'];
            str = [str, '\n'];
        end
        
        
        % unary operators (inner)
        if is_vector
            inner_unary_operators  = {'+=', '-=', '*=', '/='};
        else
            inner_unary_operators  = {'+=', '-='};
        end
        for iu = inner_unary_operators
            str = [str, onetab, 'future_constexpr_ pure_function ', name, '& operator', iu{:}, '(const ', name, ' &other);\n']; %#ok<AGROW>
        end
        str = [str, '\n'];
        
        
        % unary operators & copy assignment (with scalars)
        scalar_unary_operators = {'=', '+=', '-=', '*=', '/='};
        for su = scalar_unary_operators
            if ~strcmpi(su{:}, '=')
                str = [str, onetab, 'constexpr_ pure_function ', name, '& operator', su{:}, '(scalar val);\n']; %#ok<AGROW>
            else
                str = [str, onetab, 'future_constexpr_ pure_function ', name, '& operator', su{:}, '(scalar val);\n']; %#ok<AGROW>
            end
        end
        str = [str, '\n'];
        
        
        % copy assignment with base type
        str = [str, onetab, 'constexpr_ pure_function ', name, '& operator=(const base_type &arr);\n'];
        str = [str, '\n'];
        
        
        % closing
        str = [str, '\n'];
        str = [str, '};\n'];
        str = [str, '\n'];
        
        
        % non-member functions
        if is_vector
            str = [str, 'constexpr_ ', name, ' normalize(', name, ' arg);\n'];
            str = [str, 'constexpr_ scalar norm(const ', name, ' &arg);\n'];
            
        else
            str = [str, 'future_constexpr_ scalar sumsqr(const ', name, ' &arg);\n'];
            str = [str, 'future_constexpr_ scalar sumabs(const ', name, ' &arg);\n'];
           
        end
        str = [str, 'constexpr scalar dot(const ', name, ' &lhs, const ', name, ' &rhs);\n'];
        str = [str, 'constexpr_ ', name, ' sqrt(const ', name, ' &arg);\n'];
        str = [str, 'constexpr_ ', name, ' abs(const ', name, ' &arg);\n'];
        str = [str, '\n'];
        
        
        % binary operators (inner)
        if is_vector
            inner_binary_operators = {'+', '-', '*', '/'};
        else
            inner_binary_operators = {'+', '-'};
        end
        for ib = inner_binary_operators
            if strcmp(ib{:}, '-')
                str = [str, 'constexpr pure_function ', name, ' operator', ib{:}, '(const ', name, ' &rhs);\n'];  %#ok<AGROW>
            end
            
            str = [str, 'constexpr pure_function ', name, ' operator', ib{:}, '(const ', name, ' &lhs, const ', name, ' &rhs);\n'];  %#ok<AGROW>
        end
        str = [str, '\n'];
        
        
        % binary operators (with scalars)
        scalar_binary_operators = {'+', '-', '*', '/'};
        for sb = scalar_binary_operators
            if strcmp(sb{:}, '/')
                str = [str, 'constexpr_ pure_function ', name, ' operator', sb{:}, '(const ', name, ' &lhs, scalar val);\n'];  %#ok<AGROW>
            else
                str = [str, 'constexpr pure_function ', name, ' operator', sb{:}, '(const ', name, ' &lhs, scalar val);\n'];  %#ok<AGROW>
            end
            
            if ~(is_matrix && strcmp(sb{:}, '/'))
                str = [str, 'constexpr pure_function ', name, ' operator', sb{:}, '(scalar val, const ', name, ' &rhs);\n'];  %#ok<AGROW>
            end
            
        end
        str = [str, '\n'];
        
        
        % operator<<
        str = [str, 'std::ostream& operator<<(std::ostream &os, const ', name, ' &rhs);\n'];
        str = [str, '\n'];
        
        
        % mixed products (come with the matrix type)
        if is_matrix && (M == 3)
            companion_vector = ['Vector', Ns, 'd'];
            str              = [str, 'constexpr pure_function ', companion_vector, ' operator*(const ', name, ' &lhs, const Vector3d &rhs);\n'];
            str              = [str, 'constexpr pure_function ', name, ' outer(const ', companion_vector, ' &lhs, const Vector3d &rhs);\n'];
            str              = [str, '\n'];
            
        end
        
        
        % justify with one tab
        str = [onetab, str];
        i = 1;
        while(i < numel(str) - 3)
            if (strcmpi(str(i:i + 1), '\n') && ~strcmpi(str(i + 2:i + 3), '\n'))
                str = [str(1:i + 1), onetab, str(i + 2:end)];
                i = i + 2;
            else
                i = i + 1;
            end
        end
        
        
        % write declaration file
        str_final_decl = sprintf(str, '%s');
        if writefiles
            fid       = fopen(['declaration_', name, '.h'], 'wt');
            fprintf(fid, '%s\n', str_final_decl);
            fclose(fid);
        end
        
        
          
        %
        % Implementation file
        %
        
        str = [];
        
        
        % ctors
        
        % default
        str = [str, 'constexpr ', name, '::', name, '() : base_type{} {}\n'];
        str = [str, '\n'];
        
        % args
        ctor_args   = strrep(ctor_args, '\t', '');
        oldspaces   = ['\n', repmat(' ', 1, numel(name) + 1)];
        newspaces   = ['\n', repmat(' ', 1, 2 * numel(name) + 12)];
        ctor_args   = strrep(ctor_args, oldspaces, newspaces);
        str         = [str, 'constexpr ', name, '::', name, ctor_args, ' :\n'];
        member_list = [];
        for r = 1:M
            if r ~= 1
                member_list = [member_list, repmat(' ', 1, 20)]; %#ok<AGROW>
            end
            
            for c = 1:N - 1
                i = c + N * (r - 1);
                member_list = [member_list, membernames{i}, ', ']; %#ok<AGROW>
            end
            
            if r ~= M
                i = N + N * (r - 1);
                member_list = [member_list, membernames{i}, ',\n']; %#ok<AGROW>
            else
                i = N + N * (M - 1);
                member_list =  [member_list, membernames{i}]; %#ok<AGROW>
            end
            
        end
        str = [str, repmat(' ', 1, 9), 'base_type{ ', member_list, ' } {}\n'];
        str = [str, '\n'];
        
        % scalar
        str             = [str, 'constexpr ', name, '::', name, '(scalar val) :\n'];
        member_list_val = regexprep(member_list, '(?<!\\)\w*', 'val', 'ignorecase');
        str             = [str, repmat(' ', 1, 9), 'base_type{ ', member_list_val, ' } {}\n'];
        str             = [str, '\n'];
        
        % base type
        str           = [str, 'constexpr_ ', name, '::', name, '(const base_type &arr) :\n'];
        str           = [str, repmat(' ', 1, 9), 'base_type(arr) {}\n'];
        str           = [str, '\n'];
        
        % from Vector5d/Matrix5xM
        if (N > 5)
            if is_matrix
                inputname = 'm';
                str       = [str, 'constexpr ', name, '::', name, '(const Matrix5x', Ms,' &', inputname, ',\n'];
            else
                inputname = 'v';
                str       = [str, 'constexpr ', name, '::', name, '(const Vector5d &', inputname, ',\n'];
            end
            
            ctor_args_reduced   = strrep(ctor_args_reduced, '\t', '');
            ctor_args_reduced   = strtrim(ctor_args_reduced);
            oldspaces           = ['\n', repmat(' ', 1, numel(name) + 1)];
            newspaces           = ['\n', repmat(' ', 1, 2 * numel(name) + 12)];
            leading_spaces      = repmat(' ', 1, 2 * numel(name) + 12);
            ctor_args_reduced   = strrep(ctor_args_reduced, oldspaces, newspaces);
            ctor_args_reduced   = [leading_spaces, ctor_args_reduced];
            member_list_reduced = member_list;
            for count = 0:N * M - 1
                i = mod(count, N);
                j = (count - i) / N;
                if (i < 5)
                    member_list_reduced = strrep(member_list_reduced, membernames{count + 1}, [inputname, '[', num2str(i + j * 5), ']']);
                end
                
            end
            
            str = [str, ctor_args_reduced, ':\n'];
            str = [str, repmat(' ', 1, 9), 'base_type{ ', member_list_reduced, ' } {}\n'];
            str = [str, '\n'];
            
            
            % the one that only fills the first 5 rows
            if is_matrix
                str       = [str, 'constexpr ', name, '::', name, '(const Matrix5x', Ms,' &', inputname, ') : \n'];
            else
                str       = [str, 'constexpr ', name, '::', name, '(const Vector5d &', inputname, ') : \n'];
            end
            
            for mn = membernames(:)'
                member_list_reduced = strrep(member_list_reduced, mn{:}, '0.');
            end
            
            str = [str, repmat(' ', 1, 9), 'base_type{ ', member_list_reduced, ' } {}\n'];
            str = [str, '\n'];
            
        end
        
        
        % member functions
        if is_vector
            
            % normalize
            str = [str, 'constexpr_ ', name, '& ', name, '::normalize()\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return *this /= safe_norm();\n'];
            str = [str,  '}\n'];
            str = [str, '\n'];
            
            % set norm
            str = [str, 'constexpr_ ', name, '& ', name, '::norm(scalar val)\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'if (norm() > eps) {\n'];
            str = [str, onetab, onetab, 'return normalize() *= val; \n'];
            str = [str, onetab, '}\n'];
            str = [str, onetab, 'else {\n'];
            str = [str, onetab, onetab, '(*this)[0] = val;\n'];
            str = [str, onetab, onetab, 'return *this;\n'];
            str = [str, onetab, '}\n'];
            str = [str,  '}\n'];
            str = [str, '\n'];
            
            % get norm
            str = [str, 'constexpr_ scalar ', name, '::norm() const\n'];
            str = [str, '{\n'];
            prod_formula_str = [];
            for i = 1:numel(membernames) - 1
                i_s              = num2str(i - 1);
                prod_formula_str = [prod_formula_str, '(*this)[', i_s, '] * (*this)[', i_s, '] + \n'];  %#ok<AGROW>
                prod_formula_str = [prod_formula_str, onetab, repmat(' ', 1, 17)]; %#ok<AGROW>
            end
            n_s = num2str(numel(membernames) - 1);
            prod_formula_str = [prod_formula_str, '(*this)[', n_s, '] * (*this)[', n_s, ']'];
            str = [str, onetab, 'return std::sqrt(', prod_formula_str, ');\n'];
            str = [str,  '}\n'];
            str = [str, '\n'];
            
            % get safe norm
            str = [str, 'constexpr_ scalar ', name, '::safe_norm(scalar tol) const\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return std::max(norm(), std::abs(tol));\n'];
            str = [str,  '}\n'];
            str = [str, '\n'];
            
        end
        
        
        % initializers
        
        % zeros
        str = [str, 'constexpr ', name, ' ', name, '::zeros()\n'];
        str = [str, '{\n'];
        str = [str, onetab, 'return ', name, '{};\n'];
        str = [str,  '}\n'];
        str = [str, '\n'];
        
        % ones
        str             = [str, 'constexpr ', name, ' ', name, '::ones()\n'];
        str             = [str, '{\n'];
        str             = [str, onetab, 'return ', name, '{ static_cast<scalar>(1.) };\n' ];
        str             = [str,  '}\n'];
        str             = [str, '\n'];
        
        
        % matrix access (only if is_matrix)
        if is_matrix
            
% safe access (throws on error)
%             str = [str, 'inline const scalar& ', name, '::operator()(std::size_t i, std::size_t j) const noexcept(false)\n'];
%             str = [str, '{\n'];
%             str = [str, onetab, 'if ((i < ', Ns, 'u) && (j < ', Ms, 'u)) {\n'];
%             str = [str, onetab, onetab, 'return operator[](i + ', Ns, 'u * j);\n'];
%             str = [str, onetab, '}\n'];
%             str = [str, onetab, 'else {\n'];
%             str = [str, onetab, onetab, 'std::runtime_error excp("', name, '::operator(): out of bounds.");\n'];
%             str = [str, onetab, onetab, 'std::cerr << excp.what() << std::endl;\n'];
%             str = [str, onetab, onetab, 'throw excp;\n'];
%             str = [str, onetab, '}\n'];
%             str = [str, '}\n'];
%             str = [str, '\n'];
%             
%             str = [str, 'inline scalar& ', name, '::operator()(std::size_t i, std::size_t j) noexcept(false)\n'];
%             str = [str, '{\n'];
%             str = [str, onetab, 'return const_cast<scalar &>(static_cast<', name, ' *>(this)->operator()(i, j));\n'];
%             str = [str, '}\n'];
%             str = [str, '\n'];

% unsafe access (faster)
            str = [str, 'constexpr const scalar& ', name, '::operator()(std::size_t i, std::size_t j) const\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return operator[](i + ', Ns, 'u * j);\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
            
            str = [str, 'constexpr_ scalar& ', name, '::operator()(std::size_t i, std::size_t j)\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return operator[](i + ', Ns, 'u * j);\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
            
        end
        
        
        % unary operators (inner)
        if is_vector
            indexname = 'i';
        else
            indexname = 'ij';
        end
        for iu = inner_unary_operators
            str = [str, 'future_constexpr_ ', name, '& ', name, '::operator', iu{:}, '(const ', name, ' &other)\n']; %#ok<AGROW>
            str = [str, '{\n']; %#ok<AGROW>
            
            % loop (omp simd)
            %     str = [str, '#pragma omp simd safelen(static_cast<int>(size))\n']; %#ok<AGROW>
            %     str = [str, onetab, 'for (auto ', indexname, ' = 0; ', indexname, ' < static_cast<int>(size); ++', indexname, ') {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, '(*this)[', indexname, '] ', iu{:}, ' other[', indexname, '];\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            
            % loop (pragma ivdep)
            %     str = [str, '#pragma GCC ivdep\n']; %#ok<AGROW>
            %     str = [str, onetab, 'for (auto ', indexname, ' = 0u; ', indexname, ' < size; ++', indexname, ') {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, '(*this)[', indexname, '] ', iu{:}, ' other[', indexname, '];\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            
            % std::transform
            if strcmpi(iu{:}, '+=')
                algo = 'std::plus<scalar>()';
            elseif strcmpi(iu{:}, '-=')
                algo = 'std::minus<scalar>()';
            elseif strcmpi(iu{:}, '*=')
                algo = 'std::multiplies<scalar>()';
            elseif strcmpi(iu{:}, '/=')
                algo = 'std::divides<scalar>()';
            else
                error ('inner unary operators: undefined algorithm');
            end
            str = [str, onetab, 'std::transform(cbegin(), cend(), other.cbegin(), begin(), ', algo, ');\n'];%#ok<AGROW>
            
            str = [str, onetab, 'return *this;\n']; %#ok<AGROW>
            str = [str, '}\n']; %#ok<AGROW>
            str = [str, '\n']; %#ok<AGROW>
            
        end
        
        
        % unary operators (scalar)
        if is_vector
            elem = ['v_', indexname];
        else
            elem = ['m_', indexname];
        end
        for su = scalar_unary_operators
            if strcmpi(su, '=')
                str = [str, 'future_constexpr_ ', name, '& ', name, '::operator', su{:}, '(scalar val)\n']; %#ok<AGROW>
            else
                str = [str, 'constexpr_ ', name, '& ', name, '::operator', su{:}, '(scalar val)\n']; %#ok<AGROW>
            end 
            str = [str, '{\n']; %#ok<AGROW>
            if ~strcmpi(su, '=')
                
                if strcmpi(su, '/=')
                    su_str = '*=';
                    valname = 'invval';
                    str = [str, onetab, 'const auto invval{ static_cast<scalar>(1.) / val };\n']; %#ok<AGROW>
                else
                    su_str = su{:};
                    valname = 'val';
                end
                
                % loop (omp simd)
                %         str = [str, '#pragma omp simd safelen(static_cast<int>(size))\n'];% #ok<AGROW>
                %         str = [str, onetab, 'for (auto ', indexname, ' = 0; ', indexname, ' < static_cast<int>(size); ++', indexname, ') {\n']; %#ok<AGROW>
                %         str = [str, onetab, onetab, '(*this)[', indexname, '] ', su_str, ' ', valname, ';\n']; %#ok<AGROW>
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                %
                
                % loop (pragma ivdep)
                %         str = [str, '#pragma GCC ivdep\n']; %#ok<AGROW>
                %         str = [str, onetab, 'for (auto ', indexname, ' = 0u; ', indexname, ' < size; ++', indexname, ') {\n']; %#ok<AGROW>
                %         str = [str, onetab, onetab, '(*this)[', indexname, '] ', su_str, ' ', valname, ';\n']; %#ok<AGROW>
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                
                % loop (traditional)
                str = [str, onetab, 'for (auto &&', elem, ' : *this) {\n']; %#ok<AGROW>
                str = [str, onetab, onetab, elem, ' ', su_str, ' ', valname, ';\n']; %#ok<AGROW>
                str = [str, onetab, '}\n']; %#ok<AGROW>
                
            else
                str = [str, onetab, 'std::fill(this->begin(), this->end(), val);\n']; %#ok<AGROW>
            end
            
            str = [str, onetab, 'return *this;\n']; %#ok<AGROW>
            str = [str, '}\n']; %#ok<AGROW>
            str = [str, '\n']; %#ok<AGROW>
            
        end
        
        
        % copy assignment from base_type
        str = [str, 'constexpr_ ', name, '& ', name, '::operator=(const base_type &arr)\n'];
        str = [str, '{\n'];
        str = [str, onetab, 'base_type::operator=(arr);\n'];
        str = [str, onetab, 'return *this;\n'];
        str = [str, '}\n'];
        str = [str, '\n'];
        
        
        % non-member functions
        if is_vector
            % normalize
            str = [str, 'constexpr_ ', name, ' normalize(', name, ' arg)\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return arg.normalize();\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
            
            % get norm
            str = [str, 'constexpr_ scalar norm(const ', name, ' &arg)\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return arg.norm();\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
                      
        else
            % sumsqr
            str = [str, 'future_constexpr_ scalar sumsqr(const ', name, ' &arg)\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return std::accumulate(arg.cbegin(), arg.cend(), \n'];
            str = [str, onetab, '                       static_cast<scalar>(0.), \n'];
            str = [str, onetab, '                       [](scalar accum, scalar arg_ij) { return accum + arg_ij * arg_ij; });\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
            
            % sumabs
            str = [str, 'future_constexpr_ scalar sumabs(const ', name, ' &arg)\n'];
            str = [str, '{\n'];
            str = [str, onetab, 'return std::accumulate(arg.cbegin(), arg.cend(), \n'];
            str = [str, onetab, '                       static_cast<scalar>(0.), \n'];
            str = [str, onetab, '                       [](scalar accum, scalar arg_ij) { return accum + std::abs(arg_ij); });\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
            
        end
            
        % dot product
        str             = [str, 'constexpr scalar dot(const ', name, ' &lhs, const ', name, ' &rhs)\n'];
        str             = [str, '{\n'];
        dot_formula_str = [];
        for i = 1:numel(membernames) - 1
            i_s             = num2str(i - 1);
            dot_formula_str = [dot_formula_str, 'lhs[', i_s, '] * rhs[', i_s, '] + \n'];  %#ok<AGROW>
            dot_formula_str = [dot_formula_str, onetab, repmat(' ', 1, 7)]; %#ok<AGROW>
        end
        n_s             = num2str(numel(membernames) - 1);
        dot_formula_str = [dot_formula_str, 'lhs[', n_s, '] * rhs[', n_s, ']'];
        str             = [str, onetab, 'return ', dot_formula_str, ';\n'];
        str             = [str, '}\n'];
        str             = [str, '\n'];
        
        % sqrt and abs
        for fun = {'sqrt', 'abs'}
            str = [str, 'constexpr_ ', name, ' ', fun{:}, '(const ', name, ' &arg)\n']; %#ok<AGROW>
            str = [str, '{\n']; %#ok<AGROW>
            
            % loop (needs arg as copy)
            %     str = [str, onetab, 'for (auto &&arg_', indexname, ' : arg) {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, 'arg_', indexname, ' = std::', fun{:}, '(arg_', indexname, ');\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            %     str = [str, onetab, 'return arg;\n']; %#ok<AGROW>
            
            % direct (arg as const ref)
            fun_list = [];
            if is_matrix
                for i = 0:N - 1
                    if (i > 0)
                        fun_list = [fun_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                    end
                    
                    for j = 0:M - 1
                        fun_list = [fun_list, 'std::', fun{:}, '(arg[', num2str(i + j * N), '])']; %#ok<AGROW>
                        if (i < N - 1) || (j < M - 1)
                            fun_list = [fun_list, ', ']; %#ok<AGROW>
                        end
                    end
                    
                    if (i < N - 1)
                        fun_list = [fun_list, '\n']; %#ok<AGROW>
                    end
                end
            else
                for i = 0:N - 1
                    if (i > 0)
                        fun_list = [fun_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                    end
                    fun_list = [fun_list, 'std::', fun{:}, '(arg[', num2str(i), '])']; %#ok<AGROW>
                    if (i < N - 1)
                        fun_list = [fun_list, ', \n']; %#ok<AGROW>
                    end
                end
            end
            str = [str, onetab, 'return ', name, '{ ', fun_list, ' };\n']; %#ok<AGROW>
            
            str = [str, '}\n']; %#ok<AGROW>
            str = [str, '\n']; %#ok<AGROW>
            
        end
        
        
        % non-member binary operators
        
        % inner
        for ib = inner_binary_operators
            if strcmp(ib{:}, '-')
                str = [str, 'constexpr ', name, ' operator', ib{:}, '(const ', name, ' &rhs)\n'];  %#ok<AGROW>
                str = [str, '{\n']; %#ok<AGROW>
                
                % loop (omp simd, needs rhs as copy)
                %         str = [str, '#pragma omp simd safelen(static_cast<int>(', name, '::size))\n']; %#ok<AGROW>
                %         str = [str, onetab, 'for (auto ', indexname, '= 0; ', indexname, ' < static_cast<int>(', name, '::size); ++', indexname, ') {\n']; %#ok<AGROW>
                %         str = [str, onetab, onetab, 'rhs[', indexname, '] = -rhs[', indexname, '];\n']; %#ok<AGROW>
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                %         str = [str, onetab, 'return rhs;\n']; %#ok<AGROW>
                
                % loop (pragma ivdep, needs rhs as copy)
                %         str = [str, '#pragma GCC ivdep\n']; %#ok<AGROW>
                %         str = [str, onetab, 'for (auto ', indexname, '= 0u; ', indexname, ' < ', name, '::size; ++', indexname, ') {\n']; %#ok<AGROW>
                %         str = [str, onetab, onetab, 'rhs[', indexname, '] = -rhs[', indexname, '];\n']; %#ok<AGROW>
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                %         str = [str, onetab, 'return rhs;\n']; %#ok<AGROW>
                
                % loop (traditional, needs rhs as copy)
                %         str = [str, onetab, 'for (auto &&rhs_', indexname, ' : rhs) {\n']; %#ok<AGROW>
                %         str = [str, onetab, onetab, 'rhs_', indexname, ' = -rhs_', indexname, ';\n']; %#ok<AGROW>
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                %         str = [str, onetab, 'return rhs;\n']; %#ok<AGROW>
                
                % direct (rhs const ref)
                op_list = [];
                if is_matrix
                    for i = 0:N - 1
                        if (i > 0)
                            op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                        end
                        
                        for j = 0:M - 1
                            op_list = [op_list, '-rhs[', num2str(i + j * N), ']']; %#ok<AGROW>
                            if (i < N - 1) || (j < M - 1)
                                op_list = [op_list, ', ']; %#ok<AGROW>
                            end
                        end
                        
                        if (i < N - 1)
                            op_list = [op_list, '\n']; %#ok<AGROW>
                        end
                    end
                else
                    for i = 0:N - 1
                        if (i > 0)
                            op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                        end
                        op_list = [op_list, '-rhs[', num2str(i), ']']; %#ok<AGROW>
                        if (i < N - 1)
                            op_list = [op_list, ', \n']; %#ok<AGROW>
                        end
                    end
                end
                str = [str, onetab, 'return ', name, '{ ', op_list, ' };\n']; %#ok<AGROW>
                
                
                str = [str, '}\n']; %#ok<AGROW>
                str = [str, '\n']; %#ok<AGROW>
                
            end
            
            
            str = [str, 'constexpr ', name, ' operator', ib{:}, '(const ', name, ' &lhs, const ', name, ' &rhs)\n'];  %#ok<AGROW>
            str = [str, '{\n']; %#ok<AGROW>
            
            % loop (omp simd, needs lhs as copy)
            %     str = [str, '#pragma omp simd safelen(static_cast<int>(', name, '::size))\n']; %#ok<AGROW>
            %     str = [str, onetab, 'for (auto ', indexname, ' = 0; ', indexname, ' < static_cast<int>(', name, '::size); ++', indexname, ') {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, 'lhs[', indexname, '] ', ib{:}, '= rhs[', indexname, '];\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            %     str = [str, onetab, 'return lhs;\n']; %#ok<AGROW>
            
            % loop (pragma ivdep, needs lhs as copy)
            %     str = [str, '#pragma GCC ivdep\n']; %#ok<AGROW>
            %     str = [str, onetab, 'for (auto ', indexname, ' = 0u; ', indexname, ' < ', name, '::size; ++', indexname, ') {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, 'lhs[', indexname, '] ', ib{:}, '= rhs[', indexname, '];\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            %     str = [str, onetab, 'return lhs;\n']; %#ok<AGROW>
            
            % loop (traditional, needs lhs as copy)
            %     str = [str, onetab, 'for (auto ', indexname, ' = 0u; ', indexname, ' < ', name, '::size; ++', indexname, ') {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, 'lhs[', indexname, '] ', ib{:}, '= rhs[', indexname, '];\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            %     str = [str, onetab, 'return lhs;\n']; %#ok<AGROW>
            
            % direct (both const ref)
            op_list = [];
            if is_matrix
                for i = 0:N - 1
                    if (i > 0)
                        op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                    end
                    
                    for j = 0:M - 1
                        op_list = [op_list, 'lhs[', num2str(i + j * N), '] ', ib{:}, ' rhs[', num2str(i + j * N), ']']; %#ok<AGROW>
                        if (i < N - 1) || (j < M - 1)
                            op_list = [op_list, ', ']; %#ok<AGROW>
                        end
                    end
                    
                    if (i < N - 1)
                        op_list = [op_list, '\n']; %#ok<AGROW>
                    end
                end
            else
                for i = 0:N - 1
                    if (i > 0)
                        op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                    end
                    op_list = [op_list, 'lhs[', num2str(i), '] ', ib{:}, ' rhs[', num2str(i), ']']; %#ok<AGROW>
                    if (i < N - 1)
                        op_list = [op_list, ', \n']; %#ok<AGROW>
                    end
                end
            end
            str = [str, onetab, 'return ', name, '{ ', op_list, ' };\n']; %#ok<AGROW>
            
            str = [str, '}\n']; %#ok<AGROW>
            str = [str, '\n']; %#ok<AGROW>
            
        end
        
        % scalar
        for sb = scalar_binary_operators
            if strcmpi(sb{:}, '/')
                str = [str, 'constexpr_ ', name, ' operator', sb{:}, '(const ', name, ' &lhs, scalar val)\n'];  %#ok<AGROW>
            else
                str = [str, 'constexpr ', name, ' operator', sb{:}, '(const ', name, ' &lhs, scalar val)\n'];  %#ok<AGROW>
            end
            str = [str, '{\n']; %#ok<AGROW>
            
            % loop  (omp simd, needs lhs as copy)
            %     str = [str, '#pragma omp simd safelen(static_cast<int>(', name, '::size))\n']; %#ok<AGROW>
            %     str = [str, onetab, 'for (auto ', indexname, ' = 0; ', indexname, ' < static_cast<int>(', name, '::size); ++', indexname, ') {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, 'lhs[', indexname, '] ', sb{:}, '= val;\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            %     str = [str, onetab, 'return lhs;\n']; %#ok<AGROW>
            
            % loop  (pragma ivdep, needs lhs as copy)
            %     str = [str, '#pragma GCC ivdep\n']; %#ok<AGROW>
            %     str = [str, onetab, 'for (auto ', indexname, ' = 0u; ', indexname, ' < ', name, '::size; ++', indexname, ') {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, 'lhs[', indexname, '] ', sb{:}, '= val;\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            %     str = [str, onetab, 'return lhs;\n']; %#ok<AGROW>
            
            % loop  (traditional, needs lhs as copy)
            %     str = [str, onetab, 'for (auto &&lhs_', indexname, ' : lhs) {\n']; %#ok<AGROW>
            %     str = [str, onetab, onetab, 'lhs_', indexname, ' ', sb{:}, '= val;\n']; %#ok<AGROW>
            %     str = [str, onetab, '}\n']; %#ok<AGROW>
            %     str = [str, onetab, 'return lhs;\n']; %#ok<AGROW>
            
            % direct (lhs const ref)
            if strcmpi(sb{:}, '/')
                sb_str = '*';
                str = [str, onetab, 'const auto invval{ static_cast<scalar>(1.) / val };\n']; %#ok<AGROW>
                valname = 'invval';
            else
                sb_str = sb{:};
                valname = 'val';
            end
            op_list = [];
            if is_matrix
                for i = 0:N - 1
                    if (i > 0)
                        op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                    end
                    
                    for j = 0:M - 1
                        op_list = [op_list, 'lhs[', num2str(i + j * N), '] ', sb_str, ' ', valname]; %#ok<AGROW>
                        if (i < N - 1) || (j < M - 1)
                            op_list = [op_list, ', ']; %#ok<AGROW>
                        end
                    end
                    
                    if (i < N - 1)
                        op_list = [op_list, '\n']; %#ok<AGROW>
                    end
                end
            else
                for i = 0:N - 1
                    if (i > 0)
                        op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                    end
                    op_list = [op_list, 'lhs[', num2str(i), '] ', sb_str, ' ', valname]; %#ok<AGROW>
                    if (i < N - 1)
                        op_list = [op_list, ', \n']; %#ok<AGROW>
                    end
                end
            end
            str = [str, onetab, 'return ', name, '{ ', op_list, ' };\n']; %#ok<AGROW>
            
            str = [str, '}\n']; %#ok<AGROW>
            str = [str, '\n']; %#ok<AGROW>
            
            if ~(is_matrix && strcmp(sb{:}, '/'))
                
                str = [str, 'constexpr ', name, ' operator', sb{:}, '(scalar val, const ', name, ' &rhs)\n'];  %#ok<AGROW>
                str = [str, '{\n']; %#ok<AGROW>
                
                % loop  (omp simd, needs rhs as copy)
                %         str = [str, '#pragma omp simd safelen(static_cast<int>(', name, '::size))\n']; %#ok<AGROW>
                %         str = [str, onetab, 'for (auto ', indexname, ' = 0; ', indexname, ' < static_cast<int>(', name, '::size); ++', indexname, ') {\n']; %#ok<AGROW>
                %         if ~(strcmpi(sb{:}, '-') || strcmpi(sb{:}, '/'))
                %             str = [str, onetab, onetab, 'rhs[', indexname, '] ', sb{:}, '= val;\n']; %#ok<AGROW>
                %         else
                %             str = [str, onetab, onetab, 'rhs[', indexname, '] = val ', sb{:}, ' rhs[', indexname, '];\n']; %#ok<AGROW>
                %         end
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                %         str = [str, onetab, 'return rhs;\n']; %#ok<AGROW>
                
                % loop  (omp simd, needs rhs as copy)
                %         str = [str, '#pragma GCC ivdep\n']; %#ok<AGROW>
                %         str = [str, onetab, 'for (auto ', indexname, ' = 0u; ', indexname, ' < ', name, '::size; ++', indexname, ') {\n']; %#ok<AGROW>
                %         if ~(strcmpi(sb{:}, '-') || strcmpi(sb{:}, '/'))
                %             str = [str, onetab, onetab, 'rhs[', indexname, '] ', sb{:}, '= val;\n']; %#ok<AGROW>
                %         else
                %             str = [str, onetab, onetab, 'rhs[', indexname, '] = val ', sb{:}, ' rhs[', indexname, '];\n']; %#ok<AGROW>
                %         end
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                %         str = [str, onetab, 'return rhs;\n']; %#ok<AGROW>
                
                % loop  (traditional, needs rhs as copy)
                %         str = [str, onetab, 'for (auto &&rhs_', indexname, ' : rhs) {\n']; %#ok<AGROW>
                %         if ~(strcmpi(sb{:}, '-') || strcmpi(sb{:}, '/'))
                %             str = [str, onetab, onetab, 'rhs_', indexname, ' ', sb{:}, '= val;\n']; %#ok<AGROW>
                %         else
                %             str = [str, onetab, onetab, 'rhs_', indexname, ' = val ', sb{:}, ' rhs_', indexname, ';\n']; %#ok<AGROW>
                %         end
                %         str = [str, onetab, '}\n']; %#ok<AGROW>
                %         str = [str, onetab, 'return rhs;\n']; %#ok<AGROW>
                
                % direct (rhs const ref)
                op_list = [];
                if is_matrix
                    for i = 0:N - 1
                        if (i > 0)
                            op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                        end
                        
                        for j = 0:M - 1
                            op_list = [op_list, 'val ', sb{:}, ' rhs[', num2str(i + j * N), ']']; %#ok<AGROW>
                            if (i < N - 1) || (j < M - 1)
                                op_list = [op_list, ', ']; %#ok<AGROW>
                            end
                        end
                        
                        if (i < N - 1)
                            op_list = [op_list, '\n']; %#ok<AGROW>
                        end
                    end
                else
                    for i = 0:N - 1
                        if (i > 0)
                            op_list = [op_list, onetab, repmat(' ', 1, 9 + numel(name))]; %#ok<AGROW>
                        end
                        op_list = [op_list, 'val ', sb{:}, ' rhs[', num2str(i), ']']; %#ok<AGROW>
                        if (i < N - 1)
                            op_list = [op_list, ', \n']; %#ok<AGROW>
                        end
                    end
                end
                str = [str, onetab, 'return ', name, '{ ', op_list, ' };\n']; %#ok<AGROW>
                
                str = [str, '}\n']; %#ok<AGROW>
                str = [str, '\n']; %#ok<AGROW>
                
            end
            
        end
        
        
        % operator<<
        str = [str, 'inline std::ostream& operator<<(std::ostream &os, const ', name, ' &rhs)\n'];
        str = [str, '{\n'];
        
        cout_list = [];
        if is_matrix
            for i = 0:N - 1
                if (i > 0)
                    cout_list = [cout_list, onetab, '  ']; %#ok<AGROW>
                end
                
                cout_list = [cout_list, ' << ', 'rhs.', membernames{i + 0 * N + 1}, '()', ' << '' ''']; %#ok<AGROW>
                for j = 1:M - 2
                    cout_list = [cout_list, ' ', '<< ', 'rhs.', membernames{i + j * N + 1}, '()', ' << '' ''']; %#ok<AGROW>
                end
                
                cout_list = [cout_list, ' << ', 'rhs.', membernames{i + (M - 1) * N + 1}, '()']; %#ok<AGROW>
                
                if (i < N - 1)
                    cout_list = [cout_list, ' << ''\\n'' \n']; %#ok<AGROW>
                end
            end
            
        else
            for i = 0:N - 1
                if i <  N - 1
                    cout_list = [cout_list, ' << ', 'rhs.', membernames{i + 1}, '()', ' << '' ''']; %#ok<AGROW>
                else
                    cout_list = [cout_list, ' << ', 'rhs.', membernames{i + 1}, '()']; %#ok<AGROW>
                end
            end
            
        end
        
        cout_list = [cout_list, ';'];
        str       = [str, onetab, 'os', cout_list, '\n'];
        str       = [str, onetab, 'return os;\n'];
        str       = [str, '}\n'];
        str       = [str, '\n'];
        
        
        % mixed products (come with the matrix type)
        if is_matrix && (M == 3)
            
            % mat x vec3d
            str = [str, 'constexpr ', companion_vector, ' operator*(const ', name, ' &lhs, const Vector3d &rhs)\n'];
            str = [str, '{\n'];
            matxvec3d_formula = [];
            for i = 0:N - 1
                if i > 0
                    matxvec3d_formula_cols = [onetab, repmat(' ', 1, numel(companion_vector) + 9)];
                else
                    matxvec3d_formula_cols = [];
                end
                
                for j = 0:M - 2
                    matxvec3d_formula_cols = [matxvec3d_formula_cols, 'lhs[', num2str(i + j * N), '] * rhs[', num2str(j),'] + ']; %#ok<AGROW>
                end
                matxvec3d_formula_cols = [matxvec3d_formula_cols, 'lhs[',  num2str(i + (M - 1) * N), '] * rhs[', num2str(M - 1), ']']; %#ok<AGROW>
                
                if i < N - 1
                    matxvec3d_formula = [matxvec3d_formula, matxvec3d_formula_cols, ', \n']; %#ok<AGROW>
                else
                    matxvec3d_formula = [matxvec3d_formula, matxvec3d_formula_cols]; %#ok<AGROW>
                end
            end
            str = [str, onetab, 'return ', companion_vector, '{ ', matxvec3d_formula, ' };\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
            
            
            % outer vec x vec3d
            str = [str, 'constexpr ', name, ' outer(const ', companion_vector, ' &lhs, const Vector3d &rhs)\n'];
            str = [str, '{\n'];
            outer3d_formula = [];
            for i = 0:N - 1
                if i > 0
                    outer3d_formula_cols = [onetab, repmat(' ', 1, numel(name) + 9)];
                else
                    outer3d_formula_cols = [];
                end
                
                for j = 0:M - 2
                    outer3d_formula_cols = [outer3d_formula_cols, 'lhs[',  num2str(i), '] * rhs[', num2str(j),'], ']; %#ok<AGROW>
                end
                outer3d_formula_cols = [outer3d_formula_cols, 'lhs[',  num2str(i), '] * rhs[', num2str(M - 1), ']']; %#ok<AGROW>
                
                if i < N - 1
                    outer3d_formula = [outer3d_formula, outer3d_formula_cols, ', \n']; %#ok<AGROW>
                else
                    outer3d_formula = [outer3d_formula, outer3d_formula_cols]; %#ok<AGROW>
                end
            end
            str = [str, onetab, 'return ', name, '{ ', outer3d_formula, ' };\n'];
            str = [str, '}\n'];
            str = [str, '\n'];
            
        end
        
        
        % justify with one tab
        str = [onetab, str];
        i = 2;
        while(i < numel(str) - 3)
            if (strcmpi(str(i:i + 1), '\n') && ~strcmpi(str(i + 2:i + 3), '\n') && ~strcmpi(str(i - 1), '''') && ~strcmpi(str(i + 2), ''''))
                str = [str(1:i + 1), onetab, str(i + 2:end)];
                i = i + 2;
            else
                i = i + 1;
            end
        end
             
                
        % write implementation file
        str_final_impl = sprintf(str, '%s');
        if writefiles
            fid       = fopen(['implementation_', name, '.h'], 'wt');
            fprintf(fid, '%s\n', str_final_impl);
            fclose(fid);
        end
        
        
    end


end

