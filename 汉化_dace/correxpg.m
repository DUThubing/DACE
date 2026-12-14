function  [r, dr] = correxpg(theta, d)
%CORREXPG  广义指数相关函数
%
% 调用方式:
%          r = correxpg(theta, d)
%          [r, dr] = correxpg(theta, d)
%
% 函数作用:
% 该函数用于计算 DACE/Kriging 模型中的广义指数相关函数值，
% 并在需要时返回相关函数对输入变量的一阶导数（Jacobian）。
%
% 数学形式:
%              n
%   r_i = prod exp(-theta_j * |d_ij|^theta_(n+1))
%             j=1
%
% 其中:
%   theta_(n+1) 为广义指数幂参数
%
% 若 n > 1 且 length(theta) = 2，则采用各向同性广义指数模型：
%   theta_j = theta(1),  j = 1,...,n
%   theta_(n+1) = theta(2)
%
% 输入参数:
% theta : 相关函数参数
%         - 若为长度为 2 的向量，则表示各向同性模型：
%           theta = [相关系数, 幂指数]
%         - 否则长度必须为 n+1，
%           前 n 个元素对应各维相关参数，
%           最后 1 个元素为幂指数参数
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

% 若为各向同性广义指数模型，则扩展 theta
if  n > 1 & lt == 2
  theta = [repmat(theta(1),1,n)  theta(2)];
elseif  lt ~= n+1
  error(sprintf('theta 的长度必须为 2 或 %d',n+1))
else
  theta = theta(:).';
end

% 幂指数参数
pow = theta(end);

% 前 n 个相关参数取负号，便于后续写成指数形式
tt = repmat(-theta(1:n), m, 1);

% 计算指数项: -theta_j * |d_ij|^pow
td = abs(d).^pow .* tt;

% 计算相关函数值
r = exp(sum(td,2));

% 若需要导数，则计算 Jacobian
if  nargout > 1
  % 根据链式法则:
  % dr/dx_j = -theta_j * pow * sign(d_ij) * |d_ij|^(pow-1) * r
  dr = pow * tt .* sign(d) .* (abs(d) .^ (pow-1)) .* repmat(r,1,n);
end