% 定义常量
u1 = 0.0;
rho1 = 1.0;
p1 = 1.0;
u2 = 0;
rho2 = 0.125;
p2 = 0.1;
gamma = 1.4;

% 定义p的范围，从0到1，步长0.001
p_values = 0:1e-5:2;

% 初始化结果矩阵
results = zeros(size(p_values, 2), 2);  % 第一列存储p，第二列存储F(p)

% 计算每个p对应的F(p)
for idx = 1:length(p_values)
    p = p_values(idx);
    results(idx, 1) = p;
    results(idx, 2) = F(p, pi, rhoi);
end

% 将结果保存到文件中
filename = 'result.txt';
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