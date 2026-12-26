% Silicon with holes filled by a nematic liquid crystal: rotating the director
% inside the holes tunes the H-polarised band gap.
clear; close all; p = struct('lattice','hex','r',0.42,'pol','H','n_rod',[2.2 1.6 1.6],'n_bg',3.5,'N',5);
figure('Color','w','Position',[100 100 900 380]); col = 'br'; subplot(1,2,1); hold on; deg = [0 90];
for j = 1:2, p.angle_rod = deg(j); [w,x,t] = bands_anisotropic(p); h(j,:) = plot(x,w,col(j),'LineWidth',1.2); end %#ok<SAGROW>
set(gca,'XTick',t,'XTickLabel',{'\Gamma','M','K','\Gamma'},'Box','on'); xlim(t([1 end])); ylabel('\omega a/2\pic'); legend(h(:,1),'director 0^\circ','director 90^\circ','Location','southeast');
a = 0:30:180; p.N = 4; g = zeros(numel(a),2);
M = [cosd((30:60:330)') sind((30:60:330)')]/sqrt(3); K = [cosd((0:60:300)') sind((0:60:300)')]*2/3; p.k = [M; K; (M+K)/2; (circshift(M,1)+K)/2];
for j = 1:numel(a), p.angle_rod = a(j); w = bands_anisotropic(p); g(j,:) = [max(w(1,:)) min(w(2,:))]; end
subplot(1,2,2); plot(a,g,'k','LineWidth',1.5); grid on; xlabel('director angle (deg)'); ylabel('gap edges on the whole zone boundary'); xlim([0 180]);
saveas(gcf,'example.png'); fprintf('gap width / midgap: %.3f to %.3f\n',min(2*diff(g,1,2)./sum(g,2)),max(2*diff(g,1,2)./sum(g,2)));
