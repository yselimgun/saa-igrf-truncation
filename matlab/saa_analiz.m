%% SAA_ANALIZ  Guney Atlantik Anomalisi icin kesme (truncation) analizi
% PROBLEM: SAA'yi dogru yakalamak icin kuresel harmonik serisinde kacinci
%          dereceye (N) kadar gitmek gerekir? SAA zamanla nasil degisti?
%
% GEREKENLER (hepsi ayni klasorde, MATLAB o klasorde olsun):
%   saa_analiz.m, igrfSeri.m, igrf14coeffs.txt
%   Mapping Toolbox (coastlines) ve Aerospace Toolbox (igrfmagm)
%
% KULLANIM: Run (yesil dugme). Tum script ~1-3 dakika surer.
% Bolumleri tek tek calistirmak istersen: Ctrl+Enter (ama sirayla!).

clear; clc; close all;

%% 1) Katsayi tablosunu oku ve G3, H3 matrislerine yerlestir
fid = fopen('igrf14coeffs.txt');
C = textscan(fid, ['%s %f %f' repmat(' %f', 1, 27)], 'HeaderLines', 4);
fclose(fid);

gh   = C{1};            % 'g' ya da 'h'
n    = C{2};            % derece
m    = C{3};            % alt derece
veri = [C{4:end}];      % 195 x 27  (ilk 26 sutun yillar, sonuncusu SV)
yillar = 1900:5:2025;   % 26 yil

G3 = zeros(13, 14, 26);   % G3(n, m+1, yil)
H3 = zeros(13, 14, 26);
for r = 1:numel(n)
    deger = reshape(veri(r, 1:26), 1, 1, 26);
    if strcmp(gh{r}, 'g')
        G3(n(r), m(r)+1, :) = deger;
    else
        H3(n(r), m(r)+1, :) = deger;
    end
end
fprintf('Okunan satir sayisi: %d (195 olmali)\n', numel(n));

lat = -89:2:89;  lon = -180:2:180;
[LON, LAT] = meshgrid(lon, lat);
w = cosd(LAT(:));  w = w / sum(w);        % enlem agirligi (kutuplarda noktalar sikisik)
load coastlines                            % coastlat, coastlon

%% 2) DOGRULAMA: kendi serimiz (N=13, 2025) ile igrfmagm
j = find(yillar == 2025);
F13 = igrfSeri(LAT, LON, G3(:,:,j), H3(:,:,j), 13);

h = zeros(numel(LAT), 1);
[~, ~, ~, ~, Fref] = igrfmagm(h, LAT(:), LON(:), 2025*ones(size(h)));
Fref = reshape(Fref, size(LAT));
fark = F13 - Fref;
fprintf('\nDOGRULAMA (2025, N=13, kendi kodum - igrfmagm):\n');
fprintf('  maks |fark| = %.2f nT,  RMS fark = %.2f nT\n', max(abs(fark(:))), sqrt(mean(fark(:).^2)));
fprintf('  (alan ~20000-65000 nT; fark birkac nT ise kod dogru, yuzlerce nT ise bana yaz)\n');
[Fm, k] = min(F13(:));
fprintf('  Kendi kodumun minimumu: %.0f nT, enlem %d, boylam %d  (beklenen: 22076, -27, -60)\n', Fm, LAT(k), LON(k));

%% 3) Dipol (N=1) zamanla ne yapmis?
B0yil = zeros(1, 26);
for i = 1:26
    B0yil(i) = sqrt(G3(1,1,i)^2 + G3(1,2,i)^2 + H3(1,2,i)^2);
end
figure;
plot(yillar, B0yil/1000, 'o-'); grid on
xlabel('Yıl'); ylabel('Dipol şiddeti B_0 (\muT)');
title('Dipol alanın zamanla değişimi');
exportgraphics(gcf, 'sekil_dipol_zaman.png', 'Resolution', 200);
fprintf('\nDipol B0: 1900 -> %.0f nT, 2025 -> %.0f nT (degisim %.1f %%)\n', ...
        B0yil(1), B0yil(end), 100*(B0yil(end)-B0yil(1))/B0yil(1));

%% 4) KESME ANALIZI: N = 1..13 icin hata (secilen yillar)
secilen = [1900 1950 2000 2025];
RMSN   = zeros(13, numel(secilen));     % genel RMS hata (nT)
MINHATA = zeros(13, numel(secilen));    % minimum siddet hatasi (%)
KAYMA  = zeros(13, numel(secilen));     % minimum konum kaymasi (derece)
Nyeter = zeros(1, numel(secilen));
esikSiddet = 1;     % %  (bizim secimimiz: raporda belirt)
esikKonum  = 5;     % derece

for s = 1:numel(secilen)
    jj = find(yillar == secilen(s));
    Ftam = igrfSeri(LAT, LON, G3(:,:,jj), H3(:,:,jj), 13);
    [Fmt, kt] = min(Ftam(:));
    fprintf('\n=== %d (tam model: min %.0f nT, enlem %d, boylam %d) ===\n', ...
            secilen(s), Fmt, LAT(kt), LON(kt));
    fprintf(' N | RMS (nT) | min F (nT) | min hata (%%) | kayma (derece)\n');
    for N = 1:13
        FN = igrfSeri(LAT, LON, G3(:,:,jj), H3(:,:,jj), N);
        RMSN(N, s) = sqrt(sum(w .* (FN(:) - Ftam(:)).^2));
        [FmN, kN] = min(FN(:));
        MINHATA(N, s) = 100*(FmN - Fmt)/Fmt;
        KAYMA(N, s) = acosd(min(1, sind(LAT(kN))*sind(LAT(kt)) + ...
                      cosd(LAT(kN))*cosd(LAT(kt))*cosd(LON(kN) - LON(kt))));
        fprintf('%2d | %8.0f | %9.0f | %10.1f | %8.1f\n', N, RMSN(N,s), FmN, MINHATA(N,s), KAYMA(N,s));
    end
    % "yeterli N": bu N'den sonra HER N icin hata esiklerin altinda
    ok = abs(MINHATA(:, s)) < esikSiddet & KAYMA(:, s) < esikKonum;
    Nyeter(s) = NaN;
    for i = 13:-1:1
        if ok(i), Nyeter(s) = i; else, break, end
    end
end

fprintf('\n--- SONUC: min siddet hatasi < %%%g ve konum kaymasi < %g derece olan en kucuk N ---\n', esikSiddet, esikKonum);
for s = 1:numel(secilen)
    fprintf('  %d : N = %d\n', secilen(s), Nyeter(s));
end

% Hata grafikleri
figure('Position', [100 100 1000 800]);
subplot(3,1,1);
semilogy(1:13, max(RMSN, 0.1), 'o-'); grid on
ylabel('RMS hata (nT)'); title('Seriyi N. dereceden kesmenin hatası'); legend(string(secilen), 'Location', 'northeast');
subplot(3,1,2);
plot(1:13, MINHATA, 'o-'); grid on; yline(esikSiddet, 'k--'); yline(-esikSiddet, 'k--');
ylabel('Minimum şiddet hatası (%)'); ylim([-5 10]);
subplot(3,1,3);
plot(1:13, KAYMA, 'o-'); grid on; yline(esikKonum, 'k--');
ylabel('Minimum konum kayması (°)'); xlabel('Kesme derecesi N'); ylim([0 30]);
exportgraphics(gcf, 'sekil_kesme_hatasi.png', 'Resolution', 200);

%% 5) Derece derece harita (2025)
Nler = [1 2 3 4 6 13];
figure('Position', [100 100 1300 650]);
tiledlayout(2, 3, 'TileSpacing', 'compact');
for i = 1:numel(Nler)
    nexttile
    FN = igrfSeri(LAT, LON, G3(:,:,j), H3(:,:,j), Nler(i));
    contourf(LON, LAT, FN/1000, 20, 'LineColor', 'none'); hold on
    plot(coastlon, coastlat, 'k');
    clim([20 66]); axis tight
    title(sprintf('N = %d', Nler(i)));
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = '\muT';
sgtitle('2025: seriyi derece derece büyütünce alan haritası');
exportgraphics(gcf, 'sekil_derece_haritalari.png', 'Resolution', 200);

%% 6) Zaman icinde SAA minimumu (kendi kodumuzla): N=13 ve N=6
minF13 = zeros(1, 26);  minLon13 = zeros(1, 26);  minLat13 = zeros(1, 26);
minF6  = zeros(1, 26);  minLon6  = zeros(1, 26);
for i = 1:26
    F13i = igrfSeri(LAT, LON, G3(:,:,i), H3(:,:,i), 13);
    [minF13(i), k13] = min(F13i(:));  minLat13(i) = LAT(k13);  minLon13(i) = LON(k13);
    F6i  = igrfSeri(LAT, LON, G3(:,:,i), H3(:,:,i), 6);
    [minF6(i), k6] = min(F6i(:));     minLon6(i) = LON(k6);
end
figure('Position', [100 100 900 700]);
subplot(2,1,1);
plot(yillar, minF13/1000, 'o-', yillar, minF6/1000, 's--'); grid on
ylabel('Minimum alan (\muT)'); legend('N = 13 (tam)', 'N = 6', 'Location', 'northeast');
title('Güney Atlantik Anomalisi: şiddet ve konum');
subplot(2,1,2);
plot(yillar, minLon13, 'o-', yillar, minLon6, 's--'); grid on
xlabel('Yıl'); ylabel('Minimumun boylamı (°)');
exportgraphics(gcf, 'sekil_saa_zaman.png', 'Resolution', 200);
fprintf('\nSAA minimum siddet: 1900 -> %.0f nT, 2025 -> %.0f nT (%.1f %%)\n', minF13(1), minF13(end), 100*(minF13(end)-minF13(1))/minF13(1));
fprintf('SAA minimum boylam: 1900 -> %d, 2025 -> %d derece\n', minLon13(1), minLon13(end));

save('saa_sonuclar.mat', 'secilen', 'RMSN', 'MINHATA', 'KAYMA', 'Nyeter', 'yillar', ...
     'B0yil', 'minF13', 'minLon13', 'minLat13', 'minF6', 'minLon6');
fprintf('\nBitti. 4 sekil PNG olarak klasore kaydedildi.\n');
