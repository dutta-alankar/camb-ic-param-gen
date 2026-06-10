
a0 = 0.00781250d        ; start
a1 = 0.166667d    ; end    

N = 8
a = exp( (indgen(N+1)/double(N) * alog(a1/a0))  + alog(a0))

a = [a, 1.0]
N += 1

print, a
print, 1/a-1
z = 1/a-1

print
print


for i = 0, N do begin
   
   print, "transfer_redshift(" + strcompress(string(i+1, format='(I2)'),/remove_all) +")    = " + string(z[i], format='(F10.6)')
   print, "transfer_filename(" + strcompress(string(i+1, format='(I2)'),/remove_all) + ")    = z" + strcompress(string(z[i], format='(F10.6)'),/remove_all)  +"_transfer_k.dat"  
   print, "transfer_matterpower(" + strcompress(string(i+1, format='(I2)'),/remove_all)  +") = z" + strcompress(string(z[i], format='(F10.6)'),/remove_all) + "_power_k.dat"
   print
endfor


end



