function plot_chomp(scene,paths,labels,stats,source)
figure('Color','w','Name',"Panda "+source,'Position',[80 80 1080 470]);
tiledlayout(1,2,'Padding','compact');
nexttile; hold on; show(scene.world{1});
styles = {'k--','b-','r-'};
H = gobjects(size(paths));
for k=1:numel(paths)
    Q = paths{k};
    xyz = zeros(size(Q,1),3);
    for i=1:size(Q,1)
        T = getTransform(scene.robot,[Q(i,:) scene.fingerPosition],scene.endEffector);
        xyz(i,:) = T(1:3,4)';
    end
    H(k) = plot3(xyz(:,1),xyz(:,2),xyz(:,3),styles{k},'LineWidth',1.8);
end
axis tight; daspect([1 1 1]); grid on; view(115,24);
xlabel('X (m)'); ylabel('Y (m)'); zlabel('Z (m)');
legend(H,labels,'Location','best'); title('末端路径');
nexttile; hold on; set(gca,'YScale','log');
for k=1:numel(stats)
    v = stats(k).history;
    plot(0:numel(v)-1,v,styles{k+1},'LineWidth',1.8,'DisplayName',labels(k+1));
    plot(numel(v)-1,stats(k).cost,'ko','HandleVisibility','off');
end
grid on; legend('Location','best'); xlabel('迭代次数'); ylabel('总代价');
title('优化历史（圆圈表示返回轨迹的代价）');
sgtitle(source+"  |  "+strjoin(labels(2:end)+" 逐边检查 = "+string([stats.valid]),"    "));
end
