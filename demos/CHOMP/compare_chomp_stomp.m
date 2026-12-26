function results = compare_chomp_stomp()
% 对两种方法传入完全相同的 51×7 初值。耗时包含逐边复核，不含额外测距和绘图。
root = fileparts(mfilename('fullpath'));
results = table;
for source = ["linear","qRaw"]
    [Q0,Qc,c,scene] = run_chomp_demo(source,false);
    opts = struct('K',32,'iterations',60,'sigma',0.25,'h',10,'smoothWeight',0.15,'smoothing',2);
    previous = rng(1);
    timer = tic;
    [Qs,s] = stomp(Q0,scene,opts);
    s.seconds = toc(timer);
    rng(previous);
    assert(c.history(1)==s.history(1) && c.initialValid==s.initialValid);
    paths = {Q0,Qc,Qs};
    names = ["初始","CHOMP","STOMP"];
    stats = [rmfield(c,{'length','roughness','options'}),s];
    for k=1:2
        Q = paths{k+1};
        assert(isequal(Q([1 end],:),Q0([1 end],:)));
        assert(all(Q>=scene.qMin & Q<=scene.qMax,'all'));
        [gap,hit] = wallGap(Q,scene);
        row = table(source,names(k+1),stats(k).valid,hit,sum(vecnorm(diff(Q),2,2)), ...
            sum(diff(Q,2).^2,'all'),gap,stats(k).seconds, ...
            'VariableNames',{'Source','Method','EdgeValid','WallHit501','LengthRad','SecondDiffSq','GapMM','Seconds'});
        results = [results;row];
    end
    plot_chomp(scene,paths,names,stats,source);
    exportgraphics(gcf,fullfile(root,"compare_"+source+".png"),'Resolution',140);
end
disp(results);
writetable(results,fullfile(root,'comparison.csv'));
end

function [mm,hit] = wallGap(Q,scene)
% 额外核对 501 个配置的机器人-环境距离，自碰撞由 edgeValid 检查。
X = interp1(1:size(Q,1),Q,linspace(1,size(Q,1),501));
mm = inf;
hit = false;
for i=1:size(X,1)
    [flags,d] = checkCollision(scene.robot,[X(i,:) scene.fingerPosition],scene.world, ...
        'IgnoreSelfCollision','on','Exhaustive','on');
    if any(flags(:))
        hit = true; mm = 0; return
    end
    mm = min(mm,1000*min(d(:)));
end
assert(isfinite(mm));
end
