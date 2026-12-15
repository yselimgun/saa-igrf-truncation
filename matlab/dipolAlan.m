function F = dipolAlan(lat, lon, B0)
% Dipol modelinin yer yüzeyindeki toplam şiddeti (nT)
latP = 80.7;    % jeomanyetik kuzey kutbunun enlemi
lonP = -72.7;   % jeomanyetik kuzey kutbunun boylamı
sinPhiM = sind(lat).*sind(latP) + cosd(lat).*cosd(latP).*cosd(lon - lonP);
F = B0 .* sqrt(1 + 3*sinPhiM.^2);
end