function out = cohen_hedges(x1, x2, type)

%% Function to evaluate effect sizes using Cohen's d, Hedges' g, and confidence intervals

% Inputs:
% x1, x2        Numeric vectors containing the sample data.
%
% type          'i' for independent samples or 'p' for paired samples.
%
% Output:
% A structure containing the effect size estimates (d and g), their
% 95% confidence intervals, and the corresponding interpretation.

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                           By Derian D. Espinosa                        %
%            Biosciences PhD, Universidad de La Sabana - Colombia        %
%                        Email: derian77@outlook.com                     %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%
% References:
%
% - Holmes A, Illowsky B, and Dean S 2022 Introducción a la estadística
%   empresarial (Houston, Texas: Rice University)
%   DOI: 10.18637/jss.v020.i08
%
% - Fitts D A 2020 Commentary on "A review of effect sizes and their
%   confidence intervals, Part I: The Cohen's d family": The degrees of
%   freedom for paired-samples designs. Quant. Method. Psychol. 16 281–94
%   DOI: 10.20982/tqmp.16.4.p281
%
% - Kelley K 2007 Confidence Intervals for Standardized Effect Sizes:
%   Theory, Application, and Implementation. J. Stat. Softw. 20
%   DOI: 10.18637/jss.v020.i08
%

%
% Ensure that the input sample data are vectors.
%

x1 = x1(:);                         % Force x1 to be a column vector
x2 = x2(:);                         % Force x2 to be a column vector
type = lower(string(type));         % Convert input type to lowercase string

switch type                         % Select the calculation method based on the design
    case "i"                      % Independent samples case
        n1 = numel(x1);           % Count the number of observations in group 1
        n2 = numel(x2);           % Count the number of observations in group 2

        m1 = mean(x1, 'omitnan'); % Compute the mean of group 1, ignoring NaNs
        m2 = mean(x2, 'omitnan'); % Compute the mean of group 2, ignoring NaNs

        s1 = std(x1, 0, 'omitnan'); % Compute the sample standard deviation of group 1
        s2 = std(x2, 0, 'omitnan'); % Compute the sample standard deviation of group 2

        sp = sqrt(((n1-1)*s1^2 + (n2-1)*s2^2) / (n1+n2-2)); % Compute pooled standard deviation
        d = (m1 - m2) / sp;                                % Compute Cohen's d

        if d < 0.20                  % Check if the effect size is very small
            d_int = "very small";    % Store interpretation for d
        elseif d < 0.50              % Check if the effect size is small
            d_int = "small";         % Store interpretation for d
        elseif d < 0.80              % Check if the effect size is medium
            d_int = "medium";        % Store interpretation for d
        else                         % Otherwise, the effect size is large
            d_int = "large";         % Store interpretation for d
        end

        J = 1 - (3 / (4*(n1+n2) - 9)); % Compute Hedges' correction factor
        g = J * d;                     % Compute Hedges' g

        if g < 0.20                  % Check if Hedges' g is very small
            g_int = "very small";    % Store interpretation for g
        elseif g < 0.50              % Check if Hedges' g is small
            g_int = "small";         % Store interpretation for g
        elseif g < 0.80              % Check if Hedges' g is medium
            g_int = "medium";        % Store interpretation for g
        else                         % Otherwise, the effect size is large
            g_int = "large";         % Store interpretation for g
        end

        var_d = (n1+n2)/(n1*n2) + (d^2)/(2*(n1+n2-2)); % Approximate variance of Cohen's d
        se_d = sqrt(var_d);                              % Standard error of d
        ci_d = d + [-1 1] * 1.96 * se_d;                 % 95% confidence interval for d

        if ci_d(1) > 0                                % If CI is entirely above zero
            ci_d_int = "95% CI entirely positive: favors group 1."; % Interpret CI
        elseif ci_d(2) < 0                            % If CI is entirely below zero
            ci_d_int = "95% CI entirely negative: favors group 2."; % Interpret CI
        else                                          % If CI crosses zero
            ci_d_int = "95% CI includes 0: the effect is not clearly separated from 0."; % Interpret CI
        end

        var_g = J^2 * var_d;                          % Approximate variance of Hedges' g
        se_g = sqrt(var_g);                           % Standard error of g
        ci_g = g + [-1 1] * 1.96 * se_g;              % 95% confidence interval for g

        if ci_g(1) > 0                                % If CI is entirely above zero
            ci_g_int = "95% CI entirely positive: favors group 1."; % Interpret CI
        elseif ci_g(2) < 0                            % If CI is entirely below zero
            ci_g_int = "95% CI entirely negative: favors group 2."; % Interpret CI
        else                                          % If CI crosses zero
            ci_g_int = "95% CI includes 0: the effect is not clearly separated from 0."; % Interpret CI
        end

        out.type = "i";               % Save design type
        out.n1 = n1;                  % Save sample size for group 1
        out.n2 = n2;                  % Save sample size for group 2
        out.mean1 = m1;               % Save mean of group 1
        out.mean2 = m2;               % Save mean of group 2
        out.sd1 = s1;                 % Save standard deviation of group 1
        out.sd2 = s2;                 % Save standard deviation of group 2
        out.cohen_d = d;              % Save Cohen's d
        out.cohen_d_int = d_int;      % Save interpretation of Cohen's d
        out.ci95_d = ci_d;            % Save 95% CI for d
        out.ci95_d_int = ci_d_int;    % Save interpretation of CI for d
        out.hedges_g = g;             % Save Hedges' g
        out.hedges_g_int = g_int;     % Save interpretation of Hedges' g
        out.ci95_g = ci_g;            % Save 95% CI for g
        out.ci95_g_int = ci_g_int;    % Save interpretation of CI for g

    case "p"                          % Paired samples case
        if numel(x1) ~= numel(x2)     % Check that both vectors have the same length
            error('For paired data, x1 and x2 must have the same length.'); % Stop with an error
        end

        dif = x1 - x2;               % Compute paired differences
        n = numel(dif);              % Count the number of paired observations

        md = mean(dif, 'omitnan');   % Compute mean difference, ignoring NaNs
        sd = std(dif, 0, 'omitnan'); % Compute SD of the differences, ignoring NaNs

        d = md / sd;                 % Compute Cohen's d for paired samples

        if d < 0.20                  % Check if the effect size is very small
            d_int = "very small";    % Store interpretation for d
        elseif d < 0.50              % Check if the effect size is small
            d_int = "small";         % Store interpretation for d
        elseif d < 0.80              % Check if the effect size is medium
            d_int = "medium";        % Store interpretation for d
        else                         % Otherwise, the effect size is large
            d_int = "large";         % Store interpretation for d
        end

        J = 1 - (3 / (4*n - 5));     % Compute Hedges' correction factor for paired data
        g = J * d;                   % Compute Hedges' g

        if g < 0.20                  % Check if Hedges' g is very small
            g_int = "very small";    % Store interpretation for g
        elseif g < 0.50              % Check if Hedges' g is small
            g_int = "small";         % Store interpretation for g
        elseif g < 0.80              % Check if Hedges' g is medium
            g_int = "medium";        % Store interpretation for g
        else                         % Otherwise, the effect size is large
            g_int = "large";         % Store interpretation for g
        end

        var_d = (1/n) + (d^2 / (2*n)); % Approximate variance of paired Cohen's d
        se_d = sqrt(var_d);            % Standard error of d
        ci_d = d + [-1 1] * 1.96 * se_d; % 95% confidence interval for d

        if ci_d(1) > 0                                % If CI is entirely above zero
            ci_d_int = "95% CI entirely positive: favors group 1."; % Interpret CI
        elseif ci_d(2) < 0                            % If CI is entirely below zero
            ci_d_int = "95% CI entirely negative: favors group 2."; % Interpret CI
        else                                          % If CI crosses zero
            ci_d_int = "95% CI includes 0: the effect is not clearly separated from 0."; % Interpret CI
        end

        var_g = J^2 * var_d;                          % Approximate variance of Hedges' g
        se_g = sqrt(var_g);                           % Standard error of g
        ci_g = g + [-1 1] * 1.96 * se_g;              % 95% confidence interval for g

        if ci_g(1) > 0                                % If CI is entirely above zero
            ci_g_int = "95% CI entirely positive: favors group 1."; % Interpret CI
        elseif ci_g(2) < 0                            % If CI is entirely below zero
            ci_g_int = "95% CI entirely negative: favors group 2."; % Interpret CI
        else                                          % If CI crosses zero
            ci_g_int = "95% CI includes 0: the effect is not clearly separated from 0."; % Interpret CI
        end

        out.type = "p";               % Save design type
        out.n = n;                    % Save number of paired observations
        out.mean_difference = md;     % Save mean of the differences
        out.sd_difference = sd;       % Save standard deviation of the differences
        out.cohen_d = d;              % Save Cohen's d
        out.cohen_d_int = d_int;      % Save interpretation of Cohen's d
        out.ci95_d = ci_d;            % Save 95% CI for d
        out.ci95_d_int = ci_d_int;    % Save interpretation of CI for d
        out.hedges_g = g;             % Save Hedges' g
        out.hedges_g_int = g_int;     % Save interpretation of Hedges' g
        out.ci95_g = ci_g;            % Save 95% CI for g
        out.ci95_g_int = ci_g_int;    % Save interpretation of CI for g

    otherwise                        % If type is not recognized
        error('type must be "i" or "p".'); % Show an error message
end                                 % End of switch
end                                  % End of function
