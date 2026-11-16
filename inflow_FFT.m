%% Apply FFT to inflow to smooth signal
% Q - input
% nmodes - number of Fourier modes to include
% Output: Qnew which should be real valued.
function Qnew = inflow_FFT %(Q,nmodes)

load newflow_smoothed.dat;
Q = newflow_smoothed;
Q = downsample(Q, 4);
Q(end) = Q(1);
nmodes = 6;

tpts = length(Q);
Qf   = fft(Q);

Qf(nmodes+1:end-nmodes+1) = 0;
Qnew = ifft(Qf);
save('QNew_Smooth8.dat', 'Qnew', '-ascii');

t = linspace(0,1,tpts);
dq  = zeros(size(t));
dqo = dq;
dq(1:end-1) = diff(Qnew);
dq(end) = dq(end-1);
dqo(1:end-1) = diff(Q);
dqo(end) = dqo(end-1);
figure(1);hold on;
subplot(2,1,1); hold on;
plot(t,Q,'b',t,Qnew,'r');
subplot(2,1,2);  hold on;
plot(t,dqo,'b',t,dq,'r')
end