% 定义常量
rho = 1.0;
rhoi = 0.125;
pi = 0.1;
gamma = 1.4;

% 定义p的范围，从0到1，步长0.001
p_values = 0:1e-5:2;

% 初始化结果矩阵
results = zeros(size(p_values, 2), 2);  % 第一列存储p，第二列存储F(p)

% 计算每个p对应的F(p)
for idx = 1:length(p_values)
    p = p_values(idx);
    results(idx, 1) = p;
    results(idx, 2) = ff(p, pi, rhoi);
end

% 将结果保存到文件中
filename = 'p_vs_f.txt';
fprintf('正在保存结果到文件 %s ... \n', filename);
fid = fopen(filename, 'w');
if(fid ~= -1)
    fprintf(fid, 'p\tF(p)\n');  % 写入标题行
    fprintf(fid, '%f\t%f\n', results');  % 写入数据
    fclose(fid);
    fprintf('保存完成。\n');
else
    fprintf('无法创建文件 %s 。\n', filename);
end

% 绘制结果图
figure;
plot(results(:, 1), results(:, 2));
xlabel('p');
ylabel('F(p)');
title('F(p) vs p');