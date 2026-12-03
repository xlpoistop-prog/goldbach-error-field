import sys, zlib, struct

def convert(src, dst):
    with open(src,'rb') as f:
        assert f.readline().strip()==b'P6'
        line=f.readline()
        while line.startswith(b'#'): line=f.readline()
        w,h=map(int,line.split())
        maxv=int(f.readline())
        data=f.read(w*h*3)
    raw=b''.join(b'\x00'+data[y*w*3:(y+1)*w*3] for y in range(h))
    def chunk(t,d):
        c=t+d
        return struct.pack('>I',len(d))+c+struct.pack('>I',zlib.crc32(c)&0xffffffff)
    png=b'\x89PNG\r\n\x1a\n'
    png+=chunk(b'IHDR',struct.pack('>IIBBBBB',w,h,8,2,0,0,0))
    png+=chunk(b'IDAT',zlib.compress(raw,6))
    png+=chunk(b'IEND',b'')
    open(dst,'wb').write(png)

if __name__=='__main__':
    convert(sys.argv[1], sys.argv[2])
