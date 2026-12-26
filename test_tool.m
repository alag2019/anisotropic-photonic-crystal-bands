k = [0.23 0.11];
% 1) uniform tilted crystal: w^2 = k'*eps*k/det(eps) for H, k^2/nz^2 for E
n = [2.2 1.6 1.9]; q = struct('lattice','square','r',0.3,'n_rod',n,'n_bg',n,'angle_rod',25,'angle_bg',25,'pol','H','k',k,'N',2,'nbands',1);
R = [cosd(25) -sind(25); sind(25) cosd(25)]; e = R*diag(n(1:2).^2)*R';
assert(abs(bands_anisotropic(q)-sqrt(k*e*k'/det(e))) < 1e-10,'H wave surface');
q.pol = 'E'; assert(abs(bands_anisotropic(q)-norm(k)/1.9) < 1e-10,'E wave');
% 2) isotropic limit equals the standard scalar formulation
p = struct('lattice','hex','r',0.4,'n_rod',1,'n_bg',3.4,'pol','H','k',k,'N',3,'nbands',5); w = bands_anisotropic(p);
[m,l] = meshgrid(-3:3); G = m(:)*[1 -1/sqrt(3)]+l(:)*[0 2/sqrt(3)]; G = G(vecnorm(G,2,2) < 3+1e-6,:); ng = size(G,1); x = 2*pi*0.4*hypot(G(:,1)-G(:,1).',G(:,2)-G(:,2).');
F = ones(ng); F(x > 1e-9) = 2*besselj(1,x(x > 1e-9))./x(x > 1e-9); Q = k+G; E = 3.4^2*eye(ng)+(1-3.4^2)*pi*0.16/(sqrt(3)/2)*F;
v = sqrt(sort(real(eig((Q*Q').*inv(E))))); assert(max(abs(v(1:5)-w)) < 1e-9,'isotropic limit'); %#ok<MINV>
% 3) turning crystal axes and k together by 90 degrees changes nothing (square lattice)
p = struct('lattice','square','r',0.35,'n_rod',[2.2 1.6 1.6],'n_bg',3.5,'angle_rod',20,'pol','H','k',k,'N',4); w1 = bands_anisotropic(p);
p.angle_rod = 110; p.k = [-k(2) k(1)]; assert(max(abs(w1-bands_anisotropic(p))) < 1e-9,'rotation');
p.k = k; assert(max(abs(w1-bands_anisotropic(p))) > 1e-4,'anisotropy must matter');
disp('PASS anisotropic-photonic-crystal-bands');
