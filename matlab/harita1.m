clear; clc; close all;

yil = 2025;
lat = -89:2:89;                 % enlemler
lon = -180:2:180;               % boylamlar
[LON, LAT] = meshgrid(lon, lat);   % her (enlem, boylam) çifti için bir nokta

h = zeros(numel(LAT), 1);
yilVek = yil * ones(size(h));      % yılı da aynı boyutta vektör yap
[~, ~, ~, ~, F] = igrfmagm(h, LAT(:), LON(:), yilVek);
F = reshape(F, size(LAT));         % vektörü tekrar harita şekline getir

figure
contourf(LON, LAT, F/1000, 20, 'LineColor', 'none')
colorbar
hold on
load coastlines
plot(coastlon, coastlat, 'k')
xlabel('Boylam'); ylabel('Enlem')
title('IGRF toplam alan (\muT), 2025')

% --- Anomalinin merkezi ---
[Fmin, k] = min(F(:));
[r, c] = ind2sub(size(F), k);
fprintf('Minimum: %.0f nT, enlem %d, boylam %d\n', Fmin, LAT(r,c), LON(r,c));

% --- Dipol modeli ---
B0 = 29700;
Fd = dipolAlan(LAT, LON, B0);

figure
contourf(LON, LAT, Fd/1000, 20, 'LineColor', 'none')
colorbar; hold on
plot(coastlon, coastlat, 'k')
axis tight
xlabel('Boylam'); ylabel('Enlem')
title('Dipol modeli (\muT)')

% --- Fark: gerçek alan eksi dipol ---
fark = F - Fd;

figure
contourf(LON, LAT, fark/1000, 20, 'LineColor', 'none')
colorbar; hold on
plot(coastlon, coastlat, 'k')
axis tight
xlabel('Boylam'); ylabel('Enlem')
title('IGRF - dipol (\muT)')

% --- Zaman içinde SAA minimumu ---
yillar = [1900:10:2020, 2025];
minF   = zeros(size(yillar));
minLat = zeros(size(yillar));
minLon = zeros(size(yillar));

for i = 1:numel(yillar)
    yilVek = yillar(i) * ones(size(h));
    [~, ~, ~, ~, Fi] = igrfmagm(h, LAT(:), LON(:), yilVek);
    [minF(i), k] = min(Fi);
    minLat(i) = LAT(k);
    minLon(i) = LON(k);
end

figure
subplot(2,1,1)
plot(yillar, minF/1000, 'o-'); grid on
ylabel('Minimum alan (\muT)')
title('SAA: minimum şiddet ve konumu')
subplot(2,1,2)
plot(yillar, minLon, 'o-'); grid on
xlabel('Yıl'); ylabel('Minimumun boylamı')