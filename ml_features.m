function X = ml_features(load, T_amb)
% ML_FEATURES  Build the input (feature) matrix for the regression model.
% Each row is one time sample; the columns are simple functions of the two
% operating conditions. Using squares and the product lets a LINEAR
% regression learn a CURVED relationship.
%   columns: 1, load, T_amb, load*T_amb, load^2, T_amb^2
    load = load(:);  T_amb = T_amb(:) / 10;      % scale T_amb to similar size
    X = [ones(size(load)), load, T_amb, load.*T_amb, load.^2, T_amb.^2];
end
