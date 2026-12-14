%   DACE（Design and Analysis of Computer Experiments，计算机试验设计与分析）工具箱
%   版本 2.5，2002 年 9 月 4 日
%   版权所有 (c) 2002 Hans Bruun Nielsen 和 IMM
%
%   工具箱作用：
%   该工具箱主要用于构建和使用 DACE/Kriging 代理模型，
%   包括模型拟合、预测、回归函数、相关函数以及试验设计等功能。
%
%   模型构建
%     dacefit   - 在给定数据集、回归模型和相关函数下，
%                 通过约束非线性最小二乘法拟合 DACE/Kriging 模型。
%
%   模型预测
%     predictor - 利用已建立的 DACE 模型进行预测，
%                 并可给出均方误差（MSE）估计。
%
%   回归函数
%     regpoly0  - 零次多项式回归函数（常数项）。
%     regpoly1  - 一次多项式回归函数。
%     regpoly2  - 二次多项式回归函数。
%
%   相关函数
%     corrcubic     - 紧支撑三次多项式相关函数。
%     correxp       - 指数相关函数。
%     correxpg      - 广义指数相关函数。
%     corrgauss     - 高斯相关函数。
%     corrlin       - 紧支撑线性相关函数。
%     corrspherical - 紧支撑球形相关函数。
%     corrspline    - 紧支撑三次样条相关函数。
%
%   试验设计
%     gridsamp - 在给定范围内生成规则网格点。
%     lhsamp   - 生成拉丁超立方随机样本点。
%
%   辅助函数
%     dsmerge  - 合并重复或非常接近的设计点数据。
%
%   数据文件
%     data1.mat - 示例数据文件，包含样本点 S 和响应值 Y