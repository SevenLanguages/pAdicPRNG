N=25;
champ = champernowneBits(N); %build the champernowne sequence to our desired length
seed=seedBits(N,champ); %build the seed
integer = sym(0);
for i=1:N
    integer = integer + sym(2)^(i-1)*seed(i); %translate binary seed to decimal seed
end
disp(integer); %display the seed as an integer

function k = champernowneBits(N) %this makes the Champernowne sequence out N bits
    k = zeros(1, N); %making vector to store the sequence
    i = 0; %index
    L = 1;  %the length of a given sequence we are appending

    while i < N
        for w = 0 : 2^L - 1 %words of length L
            if i >= N 
                break %escape once sequence vector is filled in
            end
            b = dec2bin(w, L) - '0'; %the word w in L bits (the double argument pads so we have the right number of digits, even for small numbers like 1)
            len = min(L, N - i); %appends either L new bits or just fills the remaining space if we're running out of space in the vector
            k(i+1 : i+len) = b(1:len); %appending the word
            i = i + len;
        end
        L = L + 1; %go to words of greater length
    end
end

function a = seedBits(N,champ)
    a = zeros(1,N); %set up vector for seed
    a(1) = 0; %first digit is the same as in champernowne
    alpha = sym(a(1)); %alpha is p-adic integer for a truncated where calculations have so far made it
    i = 1; %set up for index
    while i < N
        fm = alpha; %set up alpha to be iterated through f
        for j = 1:i
            fm = f(fm, 2, i + 2);   %iterate alpha through f i times, set 's' parameter large so no info is truncated off yet
        end
        a(i+1) = double(mod((-1)^i * (champ(i+1) - fm), 2));   %use recursion formula from proof
        alpha = alpha + sym(2)^i * a(i+1); %update alpha to truncate at new edge of calculation
        i = i + 1; %iterate i so the recursion continues to work on next step
    end
end

function y = f(x, p, s) %this gives us the function to iterate through
    ps = p^s;
    y = mod((0.5*x^p - 0.5*x), ps);
end