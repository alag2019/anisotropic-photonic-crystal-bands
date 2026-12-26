function [w,kx,ticks] = bands_anisotropic(p)
%BANDS_ANISOTROPIC  2D photonic crystal whose rods or background are anisotropic.
%   One principal axis is along the rods (z), so the two polarisations decouple:
%   'H' (H parallel to rods) sees the in-plane tensor, 'E' sees only eps_z.
%   p.lattice 'square'|'hex', p.r radius/a, p.pol 'H'|'E'
%   p.n_rod, p.n_bg  principal indices [nx ny nz] (a scalar means isotropic)
%   p.angle_rod, p.angle_bg  in-plane rotation of the principal axes (degrees, 0)
%   p.N plane waves with |G| <= N in 2*pi/a (5), p.nbands (6), p.nk per edge (10), p.k optional k list (units 2*pi/a)
%   The path only covers one wedge of the zone; anisotropy lowers the symmetry, so
%   use p.k to look at the other wedges before claiming a complete gap.
d = struct('N',5,'nbands',6,'nk',10,'k',[],'angle_rod',0,'angle_bg',0);
for f = fieldnames(d)', if ~isfield(p,f{1}), p.(f{1}) = d.(f{1}); end, end
if strcmpi(p.lattice,'square'), b1 = [1 0]; b2 = [0 1]; Ac = 1; c = [0 0; 0.5 0; 0.5 0.5; 0 0];
else, b1 = [1 -1/sqrt(3)]; b2 = [0 2/sqrt(3)]; Ac = sqrt(3)/2; c = [0 0; 0 1/sqrt(3); 1/3 1/sqrt(3); 0 0]; end
[m,n] = meshgrid(-p.N:p.N); G = m(:)*b1+n(:)*b2; G = G(vecnorm(G,2,2) < p.N+1e-6,:); ng = size(G,1);
x = 2*pi*p.r*hypot(G(:,1)-G(:,1).',G(:,2)-G(:,2).'); F = ones(ng); q = x > 1e-9; F(q) = 2*besselj(1,x(q))./x(q); F = pi*p.r^2/Ac*F;
[ea,za] = tensor(p.n_rod,p.angle_rod); [eb,zb] = tensor(p.n_bg,p.angle_bg);
k = p.k; ticks = [];
if isempty(k)
    k = c(1,:); ticks = 0;
    for i = 1:3, k = [k; c(i,:)+(1:p.nk)'/p.nk*(c(i+1,:)-c(i,:))]; ticks(end+1) = ticks(end)+norm(c(i+1,:)-c(i,:)); end %#ok<AGROW>
end
kx = [0; cumsum(hypot(diff(k(:,1)),diff(k(:,2))))]; w = zeros(p.nbands,size(k,1));
if strcmpi(p.pol,'H'), E = inv(kron(eb,eye(ng))+kron(ea-eb,F)); E = (E+E')/2;   % block order: x then y
else, C = inv(chol(zb*eye(ng)+(za-zb)*F)); end
for i = 1:size(k,1)
    q = k(i,:)+G;
    if strcmpi(p.pol,'H'), Z = [diag(q(:,2)); -diag(q(:,1))]; M = Z'*E*Z;       % curl of H_z
    else, M = C'*diag(sum(q.^2,2))*C; end
    v = sort(real(eig((M+M')/2))); w(:,i) = sqrt(max(v(1:p.nbands),0));
end
end
function [e,z] = tensor(n,deg)
if isscalar(n), n = [n n n]; end
R = [cosd(deg) -sind(deg); sind(deg) cosd(deg)]; e = R*diag(n(1:2).^2)*R'; e = (e+e')/2; z = n(3)^2;
end
