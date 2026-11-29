import hashlib
a = open('cert5.py', encoding='utf-8').read().split('\n'); res = []
for line in open('cert6.patch', encoding='utf-8').read().split('\n')[:-1]:
    if line.startswith('@@KEEP '): i1, i2 = map(int, line.split()[1:]); res += a[i1:i2]
    elif line == '@@NEW': pass
    else: res.append(line)
s = '\n'.join(res); open('cert6.py', 'w', encoding='utf-8', newline='\n').write(s)
print(hashlib.sha256(s.encode()).hexdigest())
