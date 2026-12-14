function  [mS, mY] = dsmerge(S, Y, ds, nms, wtds, wtdy)
%DSMERGE  合并多个接近或重复的设计点数据
%
% 调用方式:
%   [mS, mY] = dsmerge(S, Y)
%   [mS, mY] = dsmerge(S, Y, ds)
%   [mS, mY] = dsmerge(S, Y, ds, nms)
%   [mS, mY] = dsmerge(S, Y, ds, nms, wtds)
%   [mS, mY] = dsmerge(S, Y, ds, nms, wtds, wtdy)
%
% 函数作用:
% 该函数用于检测并合并彼此非常接近的设计点（或重复设计点），
% 从而压缩样本集，减少冗余数据。
% 对于距离小于给定阈值 ds 的多个样本点，
% 函数会按照指定方式合并它们的设计变量 S 和响应值 Y。
%
% 输入参数:
% S    : m×n 的设计点矩阵
%        每一行表示一个设计点
%
% Y    : m×q 的响应值矩阵
%        每一行与 S 中对应行的设计点一一对应
%        若 Y 为向量，也会自动转为列向量处理
%
% ds   : 判断设计点是否相等的归一化距离阈值
%        默认值为 1e-14
%        取值范围要求为 [0, 0.5]
%
% nms  : 距离计算所用范数
%        nms = 1 : 1-范数（各坐标差绝对值之和）
%        nms = 2 : 2-范数（欧几里得距离，默认）
%        其他值 : 无穷范数（最大坐标差）
%
% wtds : 多个设计点合并时，S 的处理方式
%        wtds = 1 : 取均值（默认）
%        wtds = 2 : 取中值
%        wtds = 3 : 取聚类中心点
%
% wtdy : 多个响应值合并时，Y 的处理方式
%        wtdy = 1 : 取均值（默认）
%        wtdy = 2 : 取中值
%        wtdy = 3 : 取聚类中心点对应值
%        wtdy = 4 : 取最小值
%        wtdy = 5 : 取最大值
%
% 输出参数:
% mS   : 合并后的设计点矩阵
% mY   : 合并后的响应值矩阵
%
% 原始作者:
% hbn@imm.dtu.dk
%
% 最后更新:
% July 3, 2002

% -------------------- 检查输入数据 --------------------
[m, n] = size(S);                       % m: 设计点个数, n: 设计变量维数
sY = size(Y);

% 若 Y 是向量，则转为列向量
if min(sY) == 1
    Y = Y(:);
    lY = max(sY);
    sY = size(Y);
else
    lY = sY(1);
end

% 检查 S 和 Y 的行数是否一致
if m ~= lY
    error('S 和 Y 必须有相同的行数');
end

% -------------------- 设置距离阈值 ds --------------------
if nargin < 3
    ds = 1e-14;
elseif (ds < 0) || (ds > 0.5)
    error('ds 必须在 [0, 0.5] 范围内');
end

% -------------------- 设置距离范数 nms --------------------
if nargin < 4
    nms = 2;
elseif (nms ~= 1) && (nms ~= 2)
    nms = Inf;
end

% -------------------- 设置设计点合并方式 wtds --------------------
if nargin < 5
    wtds = 1;
else
    wtds = round(wtds);
    if (wtds < 1) || (wtds > 3)
        error('wtds 必须在 [1, 3] 范围内');
    end
end

% -------------------- 设置响应值合并方式 wtdy --------------------
if nargin < 6
    wtdy = 1;
else
    wtdy = round(wtdy);
    if (wtdy < 1) || (wtdy > 5)
        error('wtdy 必须在 [1, 5] 范围内');
    end
end

% -------------------- 开始迭代合并数据 --------------------
more = 1;                               % 是否继续查找可合并点的标志
ladr = zeros(1, ceil(m/2));             % 记录被保留的聚类中心索引

while more
    m = size(S, 1);                     % 当前剩余样本点数
    D = zeros(m, m);                    % 距离矩阵
  
    % -------------------- 对设计点进行标准化 --------------------
    % 先按列减均值、除标准差，避免各维量纲不同影响距离判断
    mS = mean(S);
    sS = std(S);
    scS = (S - repmat(mS, m, 1)) ./ repmat(sS, m, 1);
  
    % -------------------- 计算距离矩阵 D --------------------
    % 这里只计算下三角，再通过 D + D' 补成对称矩阵
    for k = 1 : m-1
        kk = k+1 : m;
        dk = abs(repmat(scS(k,:), m-k, 1) - scS(kk,:));

        if nms == 1
            % 1-范数
            D(kk, k) = sum(dk, 2);
        elseif nms == 2
            % 2-范数
            D(kk, k) = sqrt(sum(dk.^2, 2));
        else
            % 无穷范数
            D(kk, k) = max(dk, [], 2);
        end
    end

    % 补全为对称矩阵
    D = D + D';
  
    % -------------------- 查找每个点的“近邻数” --------------------
    mult = zeros(1, m);
    for j = 1 : m
        % 统计与第 j 个点距离小于 ds 的点的个数
        mult(j) = length(find(D(:, j) < ds));
    end

    % 找到拥有最多近邻的点，作为优先合并中心
    [mmult, jj] = max(mult);
  
    % 若所有点都没有可合并对象，则结束
    if mmult == 1
        more = 0;
    else
        nm = 0;

        % 依次处理所有可作为聚类中心的点
        while mmult > 1
            nm = nm + 1;
            ladr(nm) = jj;
          
            % 找到与第 jj 个点距离小于 ds 的所有邻居点
            % 这些点将被合并为一个点
            ngb = find(D(:, jj) < ds);
          
            % -------------------- 合并设计点 S --------------------
            switch wtds
            case 1
                % 用均值作为新的设计点
                S(jj, :) = mean(S(ngb, :));
            case 2
                % 用中值作为新的设计点
                S(jj, :) = median(S(ngb, :));
            case 3
                % 保留原聚类中心点
                S(jj, :) = S(jj, :);
            end
          
            % -------------------- 合并响应值 Y --------------------
            switch wtdy
            case 1
                % 用均值作为新的响应值
                Y(jj, :) = mean(Y(ngb, :));
            case 2
                % 用中值作为新的响应值
                Y(jj, :) = median(Y(ngb, :));
            case 3
                % 保留原聚类中心点对应响应
                Y(jj, :) = Y(jj, :);
            case 4
                % 取最小值
                Y(jj, :) = min(Y(ngb, :));
            case 5
                % 取最大值
                Y(jj, :) = max(Y(ngb, :));
            end
          
            % 将这些已处理邻居点标记为 0，避免重复处理
            mult(ngb) = 0;

            % 继续寻找下一个拥有最多近邻的点
            [mmult, jj] = max(mult);
        end

        % -------------------- 构造简化后的数据集 --------------------
        % 保留:
        % 1. 没有参与合并的独立点（mult > 0）
        % 2. 各个聚类中心点 ladr(1:nm)
        act = [find(mult > 0), ladr(1:nm)];
        S = S(act, :);
        Y = Y(act, :);
    end
end

% -------------------- 返回合并后的结果 --------------------
mS = S;
mY = Y;
