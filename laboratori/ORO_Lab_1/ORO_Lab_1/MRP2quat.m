function q = MRP2quat(sigma)

    qv = (2*sigma)/(1 + sigma.'*sigma);
    q4 = (1 - sigma.'*sigma)/(1 + sigma.'*sigma);
    q = [qv; q4];
    
end