function rand_vec = bounded_uniform(bounds,len1,len2)

rand_vec = (bounds(2) - bounds(1))*rand(len1,len2) + bounds(1);

end