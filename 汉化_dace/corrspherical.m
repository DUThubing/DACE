function  [r, dr] = corrspherical(theta, d)
%CORRSPHERICAL  球形相关函数
%
% 调用方式:
%          r = corrspherical(theta, d)
%          [r, dr] = corrspherical(theta, d)
%
% 函数作用:
% 该函数用于计算 DACE/Kriging 模型中的球形相关函数值，
% 并在需要时返回相关函数对输入变量的一阶导数（Jacobian）。
%
% 数学形式:
%              n
%   r_i = prod max(0, 1 - 1.5(theta_j*d_ij) + 0.5(theta_j*d_ij)^3),  i = 1,...,m
%             j=1
%
% 若 length(theta) = 1，则采用各向同性模型，
% 即所有维度共用相同的 theta_j = theta。
%
% 输入参数:
% theta : 相关函数参数
%         若为标量，则所有维度使用同一个参数
%         若为向量，则其长度必须等于数据维数 n
%
% d     : m×n 的差值矩阵
%         每一行表示一个点与某设计点之间在各维上的差值
%
% 输出参数:
% r     : m×1 的相关函数值向量
%
% dr    : m×n 的雅可比矩阵
%         表示相关函数 r 对输入变量的偏导数
%         默认假设 d(i,:) = x - S(i,:)
%         其中 S(i,:) 为第 i 个设计点
%
% 原始作者:
% hbn@imm.dtu.dk
%
% 最后更新:
% April 12, 2002

[m n] = size(d);                       % m: 差值个数, n: 数据维数

% 若 theta 为标量，则扩展为各向同性参数
if  length(theta) == 1
  theta = repmat(theta,1,n);
elseif  length(theta) ~= n
  error(sprintf('theta 的长度必须为 1 或 %d',n))
else
  theta = theta(:).';
end

% 计算各维缩放后的距离，并截断到 1
% 当 theta_j*|d_ij| >= 1 时，该维相关函数值为 0
td = min(abs(d) .* repmat(theta,m,1), 1);

% 计算各维球形相关函数值
ss = 1 - td .* (1.5 - .5*td.^2);

% 总相关函数值为各维乘积
r = prod(ss, 2);

% 若需要导数，则计算 Jacobian
if  nargout > 1
  dr = zeros(m,n);

  for  j = 1 : n
    % 第 j 维球形相关函数对输入变量的导数
    dd = 1.5 * theta(j) * sign(d(:,j)) .* (td(:,j).^2 - 1);

    % 根据乘积法则，乘上其余各维的相关函数值
    dr(:,j) = prod(ss(:,[1:j-1 j+1:n]),2) .* dd;
  end
end
