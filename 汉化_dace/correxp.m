function  [r, dr] = correxp(theta, d)
%CORREXP  指数相关函数
%
% 调用方式:
%          r = correxp(theta, d)
%          [r, dr] = correxp(theta, d)
%
% 函数作用:
% 该函数用于计算 DACE/Kriging 模型中的指数相关函数值，
% 并在需要时返回相关函数对输入变量的一阶导数（Jacobian）。
%
% 数学形式:
%              n
%   r_i = prod exp(-theta_j * |d_ij|)
%             j=1
%
% 若 length(theta) = 1，则采用各向同性模型，
% 即各维均使用相同的 theta_j = theta(1)。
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
lt = length(theta);

% 若 theta 为标量，则扩展为各向同性参数
if  lt == 1
  theta = repmat(theta,1,n);
elseif  lt ~= n
  error(sprintf('theta 的长度必须为 1 或 %d',n))
else
  theta = theta(:).';
end

% 计算指数项: -theta_j * |d_ij|
td = abs(d) .* repmat(-theta, m, 1);

% 计算相关函数值
r = exp(sum(td,2));

% 若需要导数，则计算 Jacobian
if  nargout > 1
  % 根据链式法则:
  % dr/dx_j = -theta_j * sign(d_ij) * r
  dr = repmat(-theta,m,1) .* sign(d) .* repmat(r,1,n);
end