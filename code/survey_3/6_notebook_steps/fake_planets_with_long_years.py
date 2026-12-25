# one step of the work on Data Release 3, as it was run in a notebook; it uses names that earlier steps had set
I2=[]; 
for g in ('k2','k2b','k2c','k2d','k2e'):
    d=pd.read_parquet(f'/home/claude/marion/two/out/inj_{g}.parquet'); d['g']=g; I2.append(d)
I2=pd.concat(I2,ignore_index=True); print(I2.columns.tolist(),len(I2)); print(I2.describe().round(3).to_string())
I2['grpn']=I2.g.map({'k2':'smaller red dwarfs','k2b':'larger red dwarfs','k2c':'larger red dwarfs','k2d':'orange dwarfs','k2e':'sun-like stars'})