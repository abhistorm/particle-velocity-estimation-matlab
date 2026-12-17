function [dx, dy] = piv_cross_correlation(frameA, frameB)
%PIV_CROSS_CORRELATION Estimate particle image displacement between frames.
%   Uses FFT cross-correlation, the standard PIV interrogation approach.
    A = double(frameA) - mean(double(frameA),'all');
    B = double(frameB) - mean(double(frameB),'all');
    C = ifft2(fft2(A) .* conj(fft2(B)));
    [~, idx] = max(C(:));
    [row, col] = ind2sub(size(C), idx);
    dy = row - 1; dx = col - 1;
    if dy > size(C,1)/2, dy = dy - size(C,1); end
    if dx > size(C,2)/2, dx = dx - size(C,2); end
end
