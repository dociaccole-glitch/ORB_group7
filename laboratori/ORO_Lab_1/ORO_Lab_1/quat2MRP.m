function sigma = quat2MRP(q)
    
    qv = q(1:3);
    qs = q(4);
    
    sigma = qv / (1 + qs);
end