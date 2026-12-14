function  [r, dr] = corrspline(theta, d)
%CORRSPLINE  三次样条相关函数
%
% 调用方式:
%          r = corrspline(theta, d)
%          [r, dr] = corrspline(theta, d)
%
% 函数作用:
% 该函数用于计算 DACE/Kriging 模型中的三次样条相关函数值，
% 并在需要时返回相关函数对输入变量的一阶导数（Jacobian）。
%
% 数学形式:
%              n
%   r_i = prod S(theta_j * d_ij),   i = 1,...,m
%             j=1
%
% 其中样条函数 S(x) 定义为:
%            1 - 15x^2 + 30x^3        当 0 <= x <= 0.5
%   S(x) =   1.25(1 - x)^3            当 0.5 < x < 1
%            0                        当 x >= 1
%
% 若 length(theta) = 1，则采用各向同性模型，
% 即所有维度使用相同的 theta_j = theta。
%
% 输入参数:
% theta : 相关函数参数
%         若为标量，则所有维度共用同一个参数
%         若为向量，则长度必须等于变量维数 n
%
% d     : m×n 的差值矩阵
%         每一行表示一个点与某设计点之间在各维上的差值
%
% 输出参数:
% r     : m×1 的相关函数值向量
%
% dr    : m×n 的雅可比矩阵
%         表示相关函数 r 对输入变量的偏导数
%         这里默认 d(i,:) = x - S(i,:)
%         其中 S(i,:) 为第 i 个设计点
%
% 原始作者:
% hbn@imm.dtu.dk
%
% 最后更新:
% May 30, 2002

[m n] = size(d);                       % m: 差值向量个数, n: 数据维数

% 若 theta 为标量，则扩展为各向同性参数
if  length(theta) == 1
  theta = repmat(theta,1,n);
elseif  length(theta) ~= n
  error(sprintf('theta 的长度必须为 1 或 %d',n))
else
  theta = theta(:).';
end

mn = m*n;                              % 总元素数
ss = zeros(mn,1);                      % 存储各维样条函数值

% 计算 xi = |d_ij| * theta_j
xi = reshape(abs(d) .* repmat(theta,m,1), mn,1);

% 找到样条函数不同区间对应的位置
i1 = find(xi <= 0.2);                  % 第一段区间
i2 = find(0.2 < xi & xi < 1);          % 第二段区间

% 计算第一段样条函数值
if  ~isempty(i1)
  ss(i1) = 1 - xi(i1).^2 .* (15  - 30*xi(i1));
end

% 计算第二段样条函数值
if  ~isempty(i2)
  ss(i2) = 1.25 * (1 - xi(i2)).^3;
end

% 恢复为 m×n 形式，每行对应一个差值点，每列对应一个维度
ss = reshape(ss,m,n);

% 各维相关函数乘积，得到总相关函数值
r = prod(ss, 2);

% 若需要输出导数，则计算 Jacobian
if  nargout > 1
  % u = sign(d) .* theta，用于链式法则求导
  u = reshape(sign(d) .* repmat(theta,m,1), mn,1);
  dr = zeros(mn,1);

  % 第一段的导数
  if  ~isempty(i1)
    dr(i1) = u(i1) .* ( (90*xi(i1) - 30) .* xi(i1) );
  end

  % 第二段的导数
  if  ~isempty(i2)
    dr(i2) = -3.75 * u(i2) .* (1 - xi(i2)).^2;
  end

  % 按乘积法则恢复总相关函数对各维的偏导
  ii = 1 : m;
  for  j = 1 : n
    sj = ss(:,j);                      % 暂存第 j 维样条函数值
    ss(:,j) = dr(ii);                  % 用该维导数替换
    dr(ii) = prod(ss,2);               % 其余维保持原值，求乘积
    ss(:,j) = sj;                      % 恢复原值
    ii = ii + m;
  end

  % 恢复为 m×n 的雅可比矩阵
  dr = reshape(dr,m,n);
end
