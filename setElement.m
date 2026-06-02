function [pvalues, Evalues, nuvalues,el] = setElement(pvalues, Evalues, nuvalues,el)
%% Signature
%{
input:
        el: A single element struct, representing the element to be
            modified or set. This struct contains all properties of the
            element like IDs, nodes, edges, etc.

called functions:
        fprintf():  Prints status messages and options to the Command Window.
        input():    Gets user's choice and new values.
        isnumeric():Validates user input.
        ischar():   Validates user input.

output:
        el: The modified element struct with updated properties.
%}
%% Function
    fprintf('\n--- Modifying Element [IDx:%d, IDy:%d, IDz:%d] ---\n', el.IDx, el.IDy, el.IDz);

    while true
        % Display current values
        fprintf('\nCurrent Properties:\n');
        fprintf('  1. pValue: %d\n', el.p);
        fprintf('  2. E     : %.3e\n', el.E);
        fprintf('  3. nu    : %.4f\n', el.nu);
        fprintf('-----------------------------------------\n');
        
        % Get user choice
        choiceStr = input('Select property to set (1-3), or press Enter to finish: ', 's');
        
        if isempty(choiceStr)
            % If user presses Enter, exit the modification loop
            break;
        end
        
        choice = str2double(choiceStr);
        
        if isnan(choice)
            fprintf('Invalid input. Please enter a number from 1 to 3.\n');
            continue;
        end

        switch choice
            case 1 % Set pValue
                new_p_str = input('Enter new pValue (positive integer): ', 's');
                new_p = str2double(new_p_str);
                if ~isempty(new_p) && isnumeric(new_p) && isscalar(new_p) && new_p > 0 && round(new_p) == new_p
                    el.p = new_p;
                    pvalues(el.IDx,el.IDy,el.IDz) = new_p;
                    fprintf('pValue updated to %d.\n', el.p);
                else
                    fprintf('Invalid input. pValue must be a positive integer.\n');
                end

            case 2 % Set E
                new_E_str = input('Enter new E (positive number): ', 's');
                new_E = str2double(new_E_str);
                if ~isempty(new_E) && isnumeric(new_E) && isscalar(new_E) && new_E > 0
                    el.E = new_E;
                    Evalues(el.IDx,el.IDy,el.IDz) = new_E;
                    fprintf('E updated to %.3e.\n', el.E);
                else
                    fprintf('Invalid input. E must be a positive number.\n');
                end

            case 3 % Set nu
                new_nu_str = input('Enter new nu (0 < nu < 1): ', 's');
                new_nu = str2double(new_nu_str);
                if ~isempty(new_nu) && isnumeric(new_nu) && isscalar(new_nu) && new_nu > 0 && new_nu < 1
                    el.nu = new_nu;
                    nuvalues(el.IDx,el.IDy,el.IDz) = new_nu;
                    fprintf('nu updated to %.4f.\n', el.nu);
                else
                    fprintf('Invalid input. nu must be a number between 0 and 1.\n');
                end
                
            otherwise
                fprintf('Invalid selection. Please choose a number from 1 to 3.\n');
        end
    end
    
    fprintf('--- Finished modifying element [%d, %d, %d] ---\n\n', el.IDx, el.IDy, el.IDz);
end