num_alumnos   = 100;
num_problemas = 56;

problemas_distribucion = {1:10, ... 
                          11:18, ...
                          19:25, ...
                          26:34, ...
                          35:48, ...
                          49:56};

rng('shuffle');

num_categorias   = numel(problemas_distribucion);
problemas_alumno = zeros(num_alumnos, 3);
for a = 1:num_alumnos
    
   cats = randi(num_categorias, 3, 1);
   while numel(unique(cats)) ~= 3
        cats = randi(num_categorias, 3, 1);
   end
     
   p1 = randi(numel(problemas_distribucion{cats(1)})) - 1 + problemas_distribucion{cats(1)}(1);
   p2 = randi(numel(problemas_distribucion{cats(2)})) - 1 + problemas_distribucion{cats(2)}(1);
   p3 = randi(numel(problemas_distribucion{cats(3)})) - 1 + problemas_distribucion{cats(3)}(1);
   
   problemas_alumno(a, 1:3) = [p1; p2; p3]; 
    
end

fid = fopen('problemas.txt', 'w');
for a = 1:num_alumnos
fprintf(fid, 'alumno %d, problemas = %d %d %d\n', a, problemas_alumno(a, 1:3));
end
fclose(fid);