function compare_L2
model='variant2';
load_system(fullfile(pwd,[model '.slx']));
open_system(model);
set_param(model,'ZoomFactor','FitSystem');
t=(0:0.001:10)';
u=[ones(size(t)),100*double(t<0.01),sin(t)];
for k=1:3
    job=Simulink.SimulationInput(model);
    job=job.setVariable('excitation',[t u(:,k)]);
    job=job.setModelParameter('StopTime','10','Solver','ode4','SolverType','Fixed-step','FixedStep','0.0001','SaveTime','on','TimeSaveName','tout','ReturnWorkspaceOutputs','on');
    result=sim(job);
    v=result.get('responses');
    tt=result.get('tout');
    if k==1, ts=tt(:); y=zeros(numel(ts),2,3); end
    assert(isequal(ts,tt(:)) && size(v,2)==2 && all(isfinite(v(:))));
    y(:,:,k)=v;
end
t=ts;
assert(numel(t)==100001 && abs(t(end)-10)<1e-9);
delta=squeeze(y(:,1,:)-y(:,2,:));
maxerr=max(abs(delta));
fprintf('Simulink: %d samples per signal\n',numel(t));
fprintf('Max error: %.9g %.9g %.9g\n',maxerr);
assert(max(maxerr)<1e-7);
save('results_L2.mat','t','y','maxerr');
labels={'Единичный скачок','Прямоугольный импульс единичной площади','Синусоида, 1 рад/с'};
f=figure('Name','Simulink | Вариант 2','NumberTitle','off');
theme(f,'light');
tl=tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
for k=1:3
    a=nexttile(tl);
    plot(t,y(:,1,k),'Color',[0.02 0.30 0.57],'LineWidth',2); hold on
    if k==2, idx=1:100:3001; else, idx=1:2500:numel(t); end
    plot(t(idx),y(idx,2,k),'o','Color',[0.88 0.31 0.035],'MarkerSize',5,'LineWidth',1.3);
    xlim([0 t(idx(end))]);grid on
    a.FontSize=11;
    title(labels{k},'FontSize',13);
    ylabel('y(t)');
end
xlabel(tl,'t, с');
lg=legend('Исходная схема','Эквивалентное звено','Orientation','horizontal','FontSize',12);
lg.Layout.Tile='north';
drawnow
end
