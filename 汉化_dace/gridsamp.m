function  S = gridsamp(range, q)
%GRIDSAMP  在给定范围内生成 n 维网格采样点
%
% 调用方式:
%          S = gridsamp(range, q)
%
% 函数作用:
% 该函数用于在给定变量范围内生成规则的 n 维网格点，
% 常用于数值分析、函数响应面绘制、代理模型测试和试验点构造等场景。
%
% 输入参数:
% range : 2×n 的矩阵，表示各维变量的上下界
%         第 1 行为各维下界
%         第 2 行为各维上界
%
% q     : 采样点数设定
%         - 若 q 为标量，则表示每一维都取 q 个点
%         - 若 q 为 n 维向量，则 q(j) 表示第 j 个方向上的采样点数
%
% 输出参数:
% S     : m×n 的网格点矩阵
%         其中 m = prod(q)
%         每一行表示一个 n 维采样点
%
% 说明:
% 1. 若某一维上下界相同，则该维为退化区间，此时该维只取一个固定值
% 2. 本函数采用递归方式逐维构造 n 维网格点
%
% 原始作者:
% hbn@imm.dtu.dk
% 最后更新:
% June 25, 2002

[mr n] = size(range);                    % mr: range 的行数, n: 变量维数
dr = diff(range);                        % 各维上下界之差

% 检查 range 是否为 2×n 矩阵，且下界不大于上界
if  mr ~= 2 | any(dr < 0)
  error('range must be an array with two rows and range(1,:) <= range(2,:)')
end 

sq = size(q);

% 检查 q 是否为向量，且所有元素均大于 0
if  min(sq) > 1 | any(q <= 0)
  error('q must be a vector with non-negative elements')
end

p = length(q);

% 若 q 为标量，则扩展为每一维都取相同点数
if  p == 1
  q = repmat(q,1,n);
elseif  p ~= n
  error(sprintf('length of q must be either 1 or %d',n))
end 

% 检查退化区间（即上下界相同的维度）
% 对于这类维度，实际只取一个固定值
i = find(dr == 0);
if  ~isempty(i)
  q(i) = 0*q(i);
end

% 递归生成 n 维网格点
if  n > 1
  % 先递归生成后 n-1 维的网格点
  A = gridsamp(range(:,2:end), q(2:end));

  [m p] = size(A);
  q = q(1);

  % 初始化结果矩阵:
  % 第一列先置零，后续填入第 1 维采样值
  % 后面的列由递归结果 A 重复拼接得到
  S = [zeros(m*q,1) repmat(A,q,1)];

  % 生成第 1 维上的等间距采样点
  y = linspace(range(1,1), range(2,1), q);

  % 依次将第 1 维的每个采样值填入对应区块
  k = 1:m;
  for  i = 1 : q
    S(k,1) = repmat(y(i),m,1);
    k = k + m;
  end

else
  % 一维情况，直接生成列向量
  S = linspace(range(1,1), range(2,1), q).';
end