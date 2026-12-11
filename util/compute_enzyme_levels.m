function [enzyme_levels,norm_enzyme_levels] = compute_enzyme_levels(yout,par)

%This function computes enzyme levels in an ecosystem

enzyme_levels = yout(:,par.B_ind)*par.mu;

norm_enzyme_levels = enzyme_levels./sum(enzyme_levels,2);

end