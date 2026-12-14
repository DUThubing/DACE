function [y, or1, or2, dmse] = predictor(x, dmodel)
%PREDICTOR  使用给定的 DACE 模型对输入点 x 进行预测
%
% 调用方式:
%         y = predictor(x, dmodel)
%         [y, or1] = predictor(x, dmodel)
%         [y, or1, or2] = predictor(x, dmodel)
%         [y, or1, or2, dmse] = predictor(x, dmodel)
%
% 函数作用:
% 该函数用于调用已建立好的 DACE/Kriging 模型，对给定试验点 x 的响应值进行预测。
% 根据输出参数个数的不同，还可返回：
%   - 单个点处预测值对输入变量的梯度/雅可比矩阵
%   - 预测均方误差（mse）
%   - 预测均方误差对输入变量的梯度/雅可比矩阵
%
% 输入参数:
% x      : 待预测试验点
%          若只有 1 个试验点，可为行向量或列向量
%          若有 mx 个试验点，则 x 必须为 mx×n 矩阵，每行表示一个试验点
%
% dmodel : DACE 模型结构体，通常由 dacefit 得到
%
% 输出参数:
% y    : 在 x 处的预测响应值
%
% or1  : 当 mx=1 且请求第二个输出时，
%        or1 为预测响应对输入变量的梯度向量/雅可比矩阵
%        当 mx>1 且请求第二个输出时， or1 为预测均方误差（mse）
%
% or2  : 当 mx=1 且请求第三个输出时， or2 为预测均方误差（mse）
%        当 mx>1 时，该输出通常无实际返回意义
%
% dmse : 当 mx=1 且请求第四个输出时，
%        dmse 为预测均方误差对输入变量的梯度向量/雅可比矩阵
%
% 说明:
% 1. 单点预测时:
%    - 1 个输出: 返回预测值 y
%    - 2 个输出: 返回预测值 y 和梯度 or1
%    - 3 个输出: 返回预测值 y、梯度 or1、均方误差 or2
%    - 4 个输出: 返回预测值 y、梯度 or1、均方误差 or2 及其梯度 dmse
%
% 2. 多点预测时:
%    - 1 个输出: 返回预测值 y
%    - 2 个输出: 返回预测均方误差 or1
%    - 更高阶输出不会完整计算，仅给出提示
%
% 原始作者:
% hbn@imm.dtu.dk
%
% 汉化与注释补充:
% 在不改变源代码实现逻辑的前提下，对原函数进行了中文注释补充

% 默认返回值
  or1 = NaN; or2 = NaN; dmse = NaN;
  
  % 检查模型是否存在
  if isnan(dmodel.beta)
    y = NaN;
    error('DMODEL 未找到')
  end

  % 获取训练样本点矩阵的尺寸
  [m, n] = size(dmodel.S);

  % 获取待预测点 x 的尺寸
  sx = size(x);

  % 判断是否为单个试验点
  if min(sx) == 1 & n > 1
    nx = max(sx);
    if nx == n
      mx = 1;
      x = x(:).';
    end
  else
    mx = sx(1);
    nx = sx(2);
  end

  % 检查维数是否与模型一致
  if nx ~= n
    error(sprintf('试验点的维度应为 %d', n))
  end
  
  % 对待预测点进行标准化处理
  x = (x - repmat(dmodel.Ssc(1,:), mx, 1)) ./ repmat(dmodel.Ssc(2,:), mx, 1);

  % 响应维数
  q = size(dmodel.Ysc, 2);

  % 初始化预测值矩阵
  y = zeros(mx, q);
  
  if mx == 1   % ---------- 单个试验点 ----------
    % 计算该点到所有设计样本点的差值
    dx = repmat(x, m, 1) - dmodel.S;

    if nargout > 1   % 需要梯度/雅可比矩阵
      % 计算回归函数及其导数
      [f, df] = feval(dmodel.regr, x);

      % 计算相关函数及其导数
      [r, dr] = feval(dmodel.corr, dmodel.theta, dx);

      % 标准化空间中的预测梯度/雅可比矩阵
      dy = (df * dmodel.beta).' + dmodel.gamma * dr;

      % 将梯度从标准化空间还原到原始变量空间
      or1 = dy .* repmat(dmodel.Ysc(2, :)', 1, nx) ./ repmat(dmodel.Ssc(2,:), q, 1);

      if q == 1
        % 若仅有一个响应，则转为列向量
        or1 = or1';
      end

      if nargout > 2   % 需要均方误差
        % 计算预测均方误差所需中间量
        rt = dmodel.C \ r;
        u = dmodel.Ft.' * rt - f.';
        v = dmodel.G \ u;

        % 预测均方误差
        or2 = repmat(dmodel.sigma2, mx, 1) .* repmat((1 + sum(v.^2) - sum(rt.^2))', 1, q);
        
        if nargout > 3   % 需要均方误差的梯度/雅可比矩阵
          % 计算 mse 对输入变量的导数（标准化空间）
          Gv = dmodel.G' \ v;
          g = (dmodel.Ft * Gv - rt)' * (dmodel.C \ dr) - (df * Gv)';

          % 将 mse 梯度从标准化空间还原到原始变量空间
          dmse = repmat(2 * dmodel.sigma2', 1, nx) .* repmat(g ./ dmodel.Ssc(2,:), q, 1);

          if q == 1
            % 若仅有一个响应，则转为列向量
            dmse = dmse';
          end
        end
      end

    else   % 仅预测响应值，不计算梯度和误差
      f = feval(dmodel.regr, x);
      r = feval(dmodel.corr, dmodel.theta, dx);
    end
    
    % 标准化空间中的预测值
    sy = f * dmodel.beta + (dmodel.gamma * r).';

    % 将预测值从标准化空间还原到原始响应空间
    y = (dmodel.Ysc(1,:) + dmodel.Ysc(2,:) .* sy)';
    
  else   % ---------- 多个试验点 ----------
    % 计算所有待预测点到训练样本点的差值
    dx = zeros(mx*m, n);
    kk = 1:m;
    for k = 1 : mx
      dx(kk, :) = repmat(x(k, :), m, 1) - dmodel.S;
      kk = kk + m;
    end

    % 计算回归函数与相关函数
    f = feval(dmodel.regr, x);
    r = feval(dmodel.corr, dmodel.theta, dx);
    r = reshape(r, m, mx);
    
    % 标准化空间中的预测值
    sy = f * dmodel.beta + (dmodel.gamma * r).';

    % 将预测值从标准化空间还原到原始响应空间
    y = repmat(dmodel.Ysc(1, :), mx, 1) + repmat(dmodel.Ysc(2, :), mx, 1) .* sy;
    
    if nargout > 1   % 需要均方误差
      % 计算多点预测的均方误差
      rt = dmodel.C \ r;
      u = dmodel.G \ (dmodel.Ft.' * rt - f.');
      or1 = repmat(dmodel.sigma2, mx, 1) .* repmat((1 + colsum(u.^2) - colsum(rt.^2))', 1, q);

      if nargout > 2
        disp('来自 PREDICTOR 的警告：多点预测时仅计算了 y 和 or1 = mse')
      end
    end
  end


% >>>>>>>>>>>>>>>>   辅助函数  ====================

function s = colsum(x)
%COLSUM  计算矩阵 x 的列和
%
% 输入参数:
% x : 输入矩阵
%
% 输出参数:
% s : 若 x 为行向量，则直接返回 x
%     否则返回各列元素之和

if size(x, 1) == 1
  s = x;
else
  s = sum(x);
end