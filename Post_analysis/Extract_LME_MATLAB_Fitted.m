function [slope,fixed_intercept, random_intercepts,confCI,pValue_slope,Rsqrd,Rsqrd_mod] = Extract_LME_MATLAB_Fitted(lme,x_input,y_input,subject_group)
    %This extracts lme info by fitting with MATLAB fitted() function.
    %Also, here I am including a fixed-effect intercept term in the lmes
    %Extract values from LME for storage and plotting:
    fixed_effect = fixedEffects(lme);
    slope = fixed_effect(end);
    fixed_intercept = fixed_effect(1);
    random_intercepts = randomEffects(lme);
    confCI = coefCI(lme);
    pValue_slope = anova(lme).pValue;
    Rsqrd = lme.Rsquared.Ordinary; 

    %Now compute a new set of y values for plotting
    x_plotting = x_input;
    %y_plotting = fitted(lme); %These are the conditional values fitted from lme (with a BLUP term)
    random_intercepts_expanded = nan(size(y_input));
    trials = length(subject_group)/max(subject_group);
    for i = 1:max(subject_group)
        random_intercepts_expanded((i-1)*trials+1:i*trials) = random_intercepts(i);
    end
    y_plotting = y_input - random_intercepts_expanded; %Removing random intercepts from individual data

    
    y_fittedline = slope*x_input; %This is the predicted value by fixed effects alone.
    %Create a fitted line for plotting, but also add the mean intercepts to the line. Note that this is strictly for visualization purpose - the intercept are random effects
    y_fittedline = y_fittedline + fixed_intercept;

    var_fitted = var(y_fittedline);
    Rsqrd_mod = var_fitted/(var_fitted+lme.MSE);%This is supposed to be the modified R^2 that Sanchez 2019 used. I think this is correct but Im not 100% sure...
    
   %Plotting
   %Set plotting parameters
    colors_subject = turbo(15); %for plotting subject specific data
    %Turbo is a good colormap but some colors are too bright on white background. Adjusts its brightness down a bit
    colors_hsv = rgb2hsv(colors_subject); 
    colors_hsv(:,3) = colors_hsv(:,3) * 0.8;  % Reduce brightness (value)
    colors_subject= hsv2rgb(colors_hsv);
    marker_size = 20; %Size of individual data points as scatter
    line_width = 2;

    hold on
    plot(x_plotting,y_fittedline,'LineWidth',line_width,'Color',[0.5, 0.5, 0.5]);
    for i = 1:max(subject_group)
        indices = (i-1)*trials+1:i*trials; 
        scatter(x_plotting(indices),y_plotting(indices),marker_size,'filled', 'MarkerFaceAlpha', 1,"MarkerFaceColor",colors_subject(i,:))
    end
    %Plot the fitted line
    hold off
    box off
end

