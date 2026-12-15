function F = igrfSeri(lat, lon, G, H, N)
% IGRFSERI  Kuresel harmonik serisini N. dereceye kadar toplar, toplam alan siddetini verir (nT).
%
%   F = igrfSeri(lat, lon, G, H, N)
%
%   lat, lon : jeodezik enlem ve boylam (derece), ayni boyutta matris/vektor
%   G, H     : 13x14 katsayi matrisleri (nT). G(n, m+1) = g_n^m ,  H(n, m+1) = h_n^m
%   N        : serinin kesildigi derece (1..13). N=1 dipol, N=13 tam model
%   F        : toplam siddet (nT), lat ile ayni boyutta. Deniz seviyesi (yukseklik = 0).
%
% Yontem:
%   1) Jeodezik enlem (WGS84) -> jeosentrik r ve ortak enlem (theta)
%   2) Her n, m icin Schmidt yari-normalize Legendre fonksiyonu (legendre(...,'sch'))
%   3) Theta'ya gore turev: MERKEZI FARK  dP = (P(theta+d) - P(theta-d)) / (2d)
%   4) Br, Btheta, Bphi toplanir;  F = sqrt(Br^2 + Btheta^2 + Bphi^2)

    boyut = size(lat);
    lat = lat(:)';  lon = lon(:)';           % satir vektoru yap

    % --- 1) jeodezik -> jeosentrik (h = 0) ---
    a  = 6378.137;                           % WGS84 ekvator yaricapi (km)
    f  = 1/298.257223563;                    % basiklik
    e2 = f*(2 - f);
    phi = lat*pi/180;
    Nr  = a ./ sqrt(1 - e2*sin(phi).^2);
    x   = Nr .* cos(phi);
    z   = Nr*(1 - e2) .* sin(phi);
    r   = sqrt(x.^2 + z.^2);                 % yaricap (km)
    th  = pi/2 - atan2(z, x);                % ortak enlem (rad)
    ph  = lon*pi/180;
    aref = 6371.2;                           % IGRF referans yaricapi (km)
    d = 1e-5;                                % sayisal turev adimi (rad)

    Br = zeros(size(th));  Bt = Br;  Bp = Br;

    % --- 2-4) seriyi topla ---
    for n = 1:N
        s  = (aref ./ r).^(n + 2);
        P  = legendre(n, cos(th),     'sch');    % (n+1) x nokta sayisi
        Pa = legendre(n, cos(th + d), 'sch');
        Pb = legendre(n, cos(th - d), 'sch');
        dP = (Pa - Pb) / (2*d);                  % merkezi fark
        for m = 0:n
            g  = G(n, m + 1);
            hh = H(n, m + 1);
            cs = g*cos(m*ph) + hh*sin(m*ph);
            sn = g*sin(m*ph) - hh*cos(m*ph);
            Br = Br + (n + 1) * s .* cs .* P(m + 1, :);
            Bt = Bt - s .* cs .* dP(m + 1, :);
            Bp = Bp + s .* m .* sn .* P(m + 1, :) ./ sin(th);
        end
    end

    F = reshape(sqrt(Br.^2 + Bt.^2 + Bp.^2), boyut);
end
