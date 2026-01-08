function [output, dyn_ref]= calculate_phase(Sn, Sp, Sm, q, HampelWin, HampelStd, SmoothWin, return_type)
    if nargin < 8, return_type = 'phase'; end
    dynamic_ref = Sn - q .* Sp;
    dyn_ref = dynamic_ref;
    signal = Sn .* conj(dynamic_ref);
    final_signal = abs(Sn) .* exp(1i * angle(signal));
    if strcmp(return_type, 'signal'), output = final_signal; return; end
    signal_hampel = hampel(real(final_signal), HampelWin, HampelStd) + 1i * hampel(imag(final_signal), HampelWin, HampelStd);
    signal_smooth = smooth(real(signal_hampel), SmoothWin) + 1i * smooth(imag(signal_hampel), SmoothWin);
    if strcmp(return_type, 'phase'), output = angle(signal_smooth); else, error('未知的返回类型'); end
end
