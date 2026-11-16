function RunCode(func_name,Name,id, kus)

switch func_name
    case 'Run'
        
        %args = input('Two inputs separated by comma (1: 0 Nom pars, 1 Opt pars; 2: iteration #)\n','s');
        
        %Extracting the numbers from the string
        %args_split = split(args, ',');
        %args_array = str2double(args_split(1:2));
        arg1 = 0;  %args_array(1); NOTE MAKE 1 IF RUN WITH OPTIMIZED PARAMETER VALUES
        arg2 = id; %args_array(2); ITERATION NUMBER OR RADIUS VALUE 
        %arg1 = args_array(1);
        %arg2 = args_array(2);
        
        Run_Model(arg1, arg2, Name,kus);

    case 'Plot'
        %arg = input('Plot inputs? (Arg 1: iteration number) \n', 's');
        arg = id;
        filename = strcat('output_', num2str(arg), '.2df');
        disp(filename)
        Plot_Model_Data(filename, Name,kus);
    
    case 'Sens'
        % Clear workspace and compile c and fortran code
        !chmod +x sor06
        !make clean
        !make

        iterations = 1;
        randomize  = 0;

        if iterations > 1 
            delete(gcp('nocreate'))
            parpool('local', iterations)
            
            rng('Shuffle');
            rt = -1+2*rand(27,iterations); % Matrix 27 x iterations - Note this problem has 27 parameters
            for i = 1:iterations
                [sens,pars] = Run_Sensitivities(Name,rt(:,i),randomize,i,1);
                s = struct("sens",sens,"pars",pars); 
                save(sprintf("SensOut_%s_%d.mat",Name,i),"-fromstruct",s);
                %save(sprintf("SensOut_2%s_%d.mat",Name,i),"-fromstruct",s);
            end
        else
            rt = zeros(27,1); 
            disp('calling sens')
            [sens,pars] = Run_Sensitivities(Name,rt,randomize,0, 1);
            s = struct("sens",sens,"pars",pars); 
            save(sprintf('SensOut_%s_%d.mat', Name, 19), '-struct', 's');
        end
    
    case 'Opt'
        % pars_names = {'f1g1' 'f3g1' 'f1g2' 'f3g2' 'f1g3' 'f3g3' 'f1g4' 'f3g4' 'f2' ...   % 1-9
        %       'fs1g1' 'fs3g1' 'fs1g2' 'fs3g2' 'fs1g4' 'fs3g4' 'fs2' ...  %10-16
        %      'alpha_1' 'lrr_1' 'rm_1' 'alpha_2' 'lrr_2' 'rm_2' 'alpha_4' 'lrr_4' 'rm_4' 'beta' 'p0'}; %17-27

        %INDMAP = [2 4 6 8 11 13 15 16 17 20 23 27];
        % iterations = 8;
        % randomize  = 1;
        
        INDMAP = [2 4 6 8 13 15];
        iterations = 1;
        randomize  = 0;
        
        Run_Optimization(INDMAP,iterations,Name,randomize);

    otherwise
        disp('Incorrect input')
        new_input = input('Please retype the input below \n', 's');
        RunCode(new_input,Name)
end
end
