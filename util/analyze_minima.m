function [first_fc,lowest_fc,n_min, first_min_t] = analyze_minima(y,t)

%This function takes in a timecourse and computes the local minima,
%returning the lowest minimum, the peak number of the lowest minimum, and
%the value of the first minimum

min_inds = islocalmin(y);

all_mins = y(min_inds);

[lowest_min,n_min] = min(all_mins);

if length(all_mins) > 0
    first_min = all_mins(1);
    
    if exist('t','var') 

   first_min_t = t(find(min_inds,1,'first'));
    end
else
    first_min = NaN;
    first_min_t = NaN;
end

if isempty(lowest_min)
    lowest_min = NaN;
    n_min = NaN;
end

first_fc = first_min/y(1);
lowest_fc = lowest_min/y(1);

end