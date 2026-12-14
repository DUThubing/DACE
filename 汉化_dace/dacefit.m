function  [dmodel, perf] = dacefit(S, Y, regr, corr, theta0, lob, upb)
%DACEFIT  对给定数据集进行 DACE/Kriging 模型拟合
%
% 调用方式:
%   [dmodel, perf] = dacefit(S, Y, regr, corr, theta0)
%   [dmodel, perf] = dacefit(S, Y, regr, corr, theta0, lob, upb)
%
% 函数作用:
% 该函数用于根据输入样本点 S、响应值 Y、回归模型 regr 和相关函数 corr，
% 拟合一个 DACE/Kriging 代理模型。
% 若给定参数上下界 lob 和 upb，则通过有界优化确定相关参数 theta；
% 否则，直接使用给定的 theta0 作为相关参数。
%
% 输入参数:
% S, Y    : 样本数据点 (S(i,:), Y(i,:)), i = 1,...,m
%           其中 S 为 m×n 设计点矩阵，每一行为一个样本点
%           Y 为 m×q 响应矩阵，每一行与 S 中对应样本点匹配
%
% regr    : 回归模型函数句柄
%
% corr    : 相关函数函数句柄
%
% theta0  : 相关函数参数 theta 的初始值
%
% lob, upb: 若提供，则分别为 theta 的下界和上界
%           若未提供，则直接使用 theta0，不再优化
%
% 输出参数:
% dmodel  : 构建好的 DACE 模型结构体，包含:
%    regr   : 回归模型函数句柄
%    corr   : 相关函数函数句柄
%    theta  : 相关函数参数
%    beta   : 广义最小二乘估计系数
%    gamma  : 相关因子
%    sigma2 : 过程方差的最大似然估计
%    S      : 标准化后的设计点
%    Ssc    : 设计点的平移与缩放因子
%    Ysc    : 响应值的平移与缩放因子
%    C      : 相关矩阵的 Cholesky 因子
%    Ft     : 去相关后的回归矩阵
%    G      : QR 分解相关矩阵，满足 Ft = Q*G'
%
% perf    : 性能信息结构体，包含:
%    nv     : 目标函数被评估的次数
%    perf   : (q+2)×nv 数组，记录每次评估时:
%             [theta; psi(theta); type]
%             其中 |type| = 1, 2, 3 分别表示:
%             'start'（起始）, 'explore'（探索）, 'move'（移动）
%             若 type 为负值，则表示该步为上坡步
%
% 原始作者:
% hbn@imm.dtu.dk
%
% 最后更新:
% September 3, 2002

% -------------------- 检查设计点与响应值 --------------------
[m, n] = size(S);                       % m: 样本点数, n: 设计变量维数
sY = size(Y);

% 若 Y 为向量，则统一转为列向量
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

% -------------------- 检查相关函数参数 --------------------
lth = length(theta0);

if nargin > 5   % 需要进行有界优化
    if length(lob) ~= lth || length(upb) ~= lth
        error('theta0, lob 和 upb 必须具有相同的长度');
    end
    if any(lob <= 0) || any(upb < lob)
        error('界限必须满足 0 < lob <= upb');
    end
else            % 不优化，直接使用 theta0
    if any(theta0 <= 0)
        error('theta0 必须是正数');
    end
end

% -------------------- 对 S 和 Y 做标准化 --------------------
mS = mean(S);
sS = std(S);
mY = mean(Y);
sY = std(Y);

% 处理“零方差维度”，避免除零
j = find(sS == 0);
if ~isempty(j)
    sS(j) = 1;
end

j = find(sY == 0);
if ~isempty(j)
    sY(j) = 1;
end

% 标准化后的设计点与响应值
S = (S - repmat(mS, m, 1)) ./ repmat(sS, m, 1);
Y = (Y - repmat(mY, m, 1)) ./ repmat(sY, m, 1);

% -------------------- 计算设计点之间的距离矩阵 D --------------------
mzmax = m * (m - 1) / 2;                % 所有非重复点对数量
ij = zeros(mzmax, 2);                   % 记录点对索引
D = zeros(mzmax, n);                    % 记录点对差值
ll = 0;

for k = 1 : m - 1
    ll = ll(end) + (1 : m - k);
    ij(ll, :) = [repmat(k, m - k, 1) (k + 1 : m)'];
    D(ll, :) = repmat(S(k, :), m - k, 1) - S(k + 1 : m, :);
end

% 若存在重复设计点，则报错
if min(sum(abs(D), 2)) == 0
    error('不允许有重复的设计点');
end

% -------------------- 构造回归矩阵 F --------------------
F = feval(regr, S);
[mF, p] = size(F);

if mF ~= m
    error('F 和 S 的行数不匹配');
end
if p > mF
    error('最小二乘问题不确定');
end

% -------------------- 组装目标函数所需参数 --------------------
par = struct('corr', corr, 'regr', regr, 'y', Y, 'F', F, ...
             'D', D, 'ij', ij, 'scS', sS);

% -------------------- 确定 theta --------------------
if nargin > 5
    % 有界约束非线性优化
    [theta, f, fit, perf] = boxmin(theta0, lob, upb, par);
    if isinf(f)
        error('参数区域错误。尝试增加 upb');
    end
else
    % 直接使用给定 theta
    theta = theta0(:);
    [f, fit] = objfunc(theta, par);
    perf = struct('perf', [theta; f; 1], 'nv', 1);

    if isinf(f)
        error('参数点错误。尝试增加 theta0');
    end
end

% -------------------- 返回 DACE 模型 --------------------
dmodel = struct('regr', regr, ...
                'corr', corr, ...
                'theta', theta.', ...
                'beta', fit.beta, ...
                'gamma', fit.gamma, ...
                'sigma2', sY.^2 .* fit.sigma2, ...
                'S', S, ...
                'Ssc', [mS; sS], ...
                'Ysc', [mY; sY], ...
                'C', fit.C, ...
                'Ft', fit.Ft, ...
                'G', fit.G);


% ============================================================
% 辅助函数：计算目标函数值与拟合参数
% ============================================================
function [obj, fit] = objfunc(theta, par)
%OBJFUNC  在给定 theta 下计算目标函数值及模型拟合参数

% 初始化输出
obj = inf;
fit = struct('sigma2', NaN, 'beta', NaN, 'gamma', NaN, ...
             'C', NaN, 'Ft', NaN, 'G', NaN);

m = size(par.F, 1);

% -------------------- 构造相关矩阵 R --------------------
r = feval(par.corr, theta, par.D);      % 计算所有点对的相关值
idx = find(r > 0);                      % 仅保留正相关值
o = (1 : m)';
mu = (10 + m) * eps;                    % 在对角线上加微小扰动，提高数值稳定性

R = sparse([par.ij(idx, 1); o], ...
           [par.ij(idx, 2); o], ...
           [r(idx); ones(m, 1) + mu]);

% -------------------- Cholesky 分解 --------------------
[C, rd] = chol(R);
if rd
    return;                             % 若不是正定矩阵，则直接返回 inf
end

% -------------------- 计算最小二乘解 --------------------
C = C';                                 % 转置为下三角形式
Ft = C \ par.F;                         % 去相关回归矩阵
[Q, G] = qr(Ft, 0);

% 检查数值条件
if rcond(G) < 1e-10
    if cond(par.F) > 1e15
        error('F 条件太差\n回归模型和设计点的组合不佳');
    else
        return;                         % Ft 条件差，视为无效点
    end
end

% -------------------- 求解 beta, sigma2, obj --------------------
Yt = C \ par.y;
beta = G \ (Q' * Yt);                   % 广义最小二乘估计
rho = Yt - Ft * beta;                   % 残差
sigma2 = sum(rho.^2) / m;               % 方差估计
detR = prod(full(diag(C)).^(2 / m));    % det(R)^(1/m)
obj = sum(sigma2) * detR;               % 优化目标函数

if nargout > 1
    fit = struct('sigma2', sigma2, ...
                 'beta', beta, ...
                 'gamma', rho' / C, ...
                 'C', C, ...
                 'Ft', Ft, ...
                 'G', G');
end


% ============================================================
% 辅助函数：带盒约束的优化
% ============================================================
function [t, f, fit, perf] = boxmin(t0, lo, up, par)
%BOXMIN  在正盒约束下最小化目标函数

% 初始化
[t, f, fit, itpar] = start(t0, lo, up, par);

if ~isinf(f)
    % 迭代优化
    p = length(t);
    if p <= 2
        kmax = 2;
    else
        kmax = min(p, 4);
    end

    for k = 1 : kmax
        th = t;
        [t, f, fit, itpar] = explore(t, f, fit, itpar, par);
        [t, f, fit, itpar] = move(th, t, f, fit, itpar, par);
    end
end

% 输出性能记录
perf = struct('nv', itpar.nv, 'perf', itpar.perf(:, 1 : itpar.nv));


% ============================================================
% 辅助函数：起始点设置
% ============================================================
function [t, f, fit, itpar] = start(t0, lo, up, par)
%START  生成起始点并初始化优化参数

% 初始化
t = t0(:);
lo = lo(:);
up = up(:);
p = length(t);

D = 2 .^ ([1 : p]' / (p + 2));          % 每个维度的步长因子

% 检查是否存在上下界相等的变量（等式约束）
ee = find(up == lo);
if ~isempty(ee)
    D(ee) = ones(length(ee), 1);
    t(ee) = up(ee);
end

% 若起始点超出边界，则重新设置
ng = find(t < lo | up < t);
if ~isempty(ng)
    t(ng) = (lo(ng) .* up(ng).^7).^(1 / 8);
end

ne = find(D ~= 1);                      % 记录可自由变动的维度

% -------------------- 计算起始点目标函数 --------------------
[f, fit] = objfunc(t, par);
nv = 1;

itpar = struct('D', D, ...
               'ne', ne, ...
               'lo', lo, ...
               'up', up, ...
               'perf', zeros(p + 2, 200 * p), ...
               'nv', 1);

itpar.perf(:, 1) = [t; f; 1];

if isinf(f)
    return;                             % 起始点无效
end

% -------------------- 尝试改进起始点 --------------------
if length(ng) > 1
    d0 = 16;
    d1 = 2;
    q = length(ng);

    th = t;
    fh = f;
    jdom = ng(1);

    for k = 1 : q
        j = ng(k);
        fk = fh;
        tk = th;

        DD = ones(p, 1);
        DD(ng) = repmat(1 / d1, q, 1);
        DD(j) = 1 / d0;

        alpha = min(log(lo(ng) ./ th(ng)) ./ log(DD(ng))) / 5;
        v = DD .^ alpha;
        tk = th;

        for rept = 1 : 4
            tt = tk .* v;
            [ff, fitt] = objfunc(tt, par);
            nv = nv + 1;
            itpar.perf(:, nv) = [tt; ff; 1];

            if ff <= fk
                tk = tt;
                fk = ff;

                if ff <= f
                    t = tt;
                    f = ff;
                    fit = fitt;
                    jdom = j;
                end
            else
                itpar.perf(end, nv) = -1;
                break;
            end
        end
    end

    % 若某一维主导下降，则交换步长顺序
    if jdom > 1
        D([1, jdom]) = D([jdom, 1]);
        itpar.D = D;
    end
end

itpar.nv = nv;


% ============================================================
% 辅助函数：探索步骤
% ============================================================
function [t, f, fit, itpar] = explore(t, f, fit, itpar, par)
%EXPLORE  分别沿各维方向试探搜索更优点

nv = itpar.nv;
ne = itpar.ne;

for k = 1 : length(ne)
    j = ne(k);
    tt = t;
    DD = itpar.D(j);

    % 判断当前点是否在边界上
    if t(j) == itpar.up(j)
        atbd = 1;
        tt(j) = t(j) / sqrt(DD);
    elseif t(j) == itpar.lo(j)
        atbd = 1;
        tt(j) = t(j) * sqrt(DD);
    else
        atbd = 0;
        tt(j) = min(itpar.up(j), t(j) * DD);
    end

    % 正方向探索
    [ff, fitt] = objfunc(tt, par);
    nv = nv + 1;
    itpar.perf(:, nv) = [tt; ff; 2];

    if ff < f
        t = tt;
        f = ff;
        fit = fitt;
    else
        itpar.perf(end, nv) = -2;

        % 若正方向无改进，且不在边界，则尝试反方向
        if ~atbd
            tt(j) = max(itpar.lo(j), t(j) / DD);
            [ff, fitt] = objfunc(tt, par);
            nv = nv + 1;
            itpar.perf(:, nv) = [tt; ff; 2];

            if ff < f
                t = tt;
                f = ff;
                fit = fitt;
            else
                itpar.perf(end, nv) = -2;
            end
        end
    end
end

itpar.nv = nv;


% ============================================================
% 辅助函数：模式移动
% ============================================================
function [t, f, fit, itpar] = move(th, t, f, fit, itpar, par)
%MOVE  沿着成功下降方向继续做模式移动

nv = itpar.nv;
ne = itpar.ne;
p = length(t);

v = t ./ th;                            % 当前移动方向比例

% 若未发生移动，则仅更新步长顺序
if all(v == 1)
    itpar.D = itpar.D([2 : p, 1]).^.2;
    return;
end

% -------------------- 沿方向继续前进 --------------------
rept = 1;
while rept
    tt = min(itpar.up, max(itpar.lo, t .* v));
    [ff, fitt] = objfunc(tt, par);
    nv = nv + 1;
    itpar.perf(:, nv) = [tt; ff; 3];

    if ff < f
        t = tt;
        f = ff;
        fit = fitt;
        v = v .^ 2;                     % 若成功，则加大步长
    else
        itpar.perf(end, nv) = -3;
        rept = 0;
    end

    % 若触碰边界，则停止移动
    if any(tt == itpar.lo | tt == itpar.up)
        rept = 0;
    end
end

itpar.nv = nv;

% 更新步长因子顺序
itpar.D = itpar.D([2 : p, 1]).^.25;