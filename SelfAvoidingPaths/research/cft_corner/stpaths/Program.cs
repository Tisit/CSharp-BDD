// Counts simple s-t paths on an n x n vertex grid for ARBITRARY s,t (plug DP, double counts:
using System.Collections.Concurrent;
// all terms positive, so relative error stays ~1e-14). Output: n sr sc tr tc count
using System.Globalization;
sealed class Tab {
  // Exact-size open addressing (no power-of-two rounding): load <= 0.82, sized from the previous layer.
  public ulong[] K; public double[] V; public int Count; ulong cap; const ulong E = ulong.MaxValue;
  public Tab(long c){ Alloc(c); }
  void Alloc(long c){ K=null; V=null; if(c>(1L<<22)) GC.Collect(2,GCCollectionMode.Forced,true,true); K=new ulong[c]; V=new double[c]; Array.Fill(K,E); cap=(ulong)c; Count=0; }
  public void Clear(){ Array.Fill(K,E); Count=0; }
  // Empty table with room for `need` entries; old arrays are dropped first, so no two-copy spike.
  public void Reset(long need){ long want=(long)(need/0.82)+1024; if(want>K.LongLength) Alloc((long)(want*1.1)); else Clear(); }
  public void Add(ulong k,double v){
    if ((double)Count >= 0.82*cap) Grow();
    ulong i=Math.BigMul(k*0x9E3779B97F4A7C15UL,cap,out _);
    while(true){ ulong c=K[i]; if(c==k){V[i]+=v;return;} if(c==E){K[i]=k;V[i]=v;Count++;return;} if(++i==cap)i=0; }
  }
  void Grow(){ var ok=K; var ov=V; Alloc((long)(ok.LongLength*1.25)+1024);
    for(long i=0;i<ok.LongLength;i++) if(ok[i]!=E) Add(ok[i],ov[i]); }
}
static class P {
  static int Get(ulong s,int p)=>(int)((s>>(2*p))&3);
  static ulong Set(ulong s,int p,int v)=>(s&~(3UL<<(2*p)))|((ulong)v<<(2*p));
  static int MatchR(ulong s,int p){int d=1;for(int q=p+1;;q++){int c=Get(s,q);if(c==1)d++;else if(c==2&&--d==0)return q;}}
  static int MatchL(ulong s,int p){int d=1;for(int q=p-1;;q--){int c=Get(s,q);if(c==2)d++;else if(c==1&&--d==0)return q;}}
  static int Partner(ulong s,int p,int c)=>c==1?MatchR(s,p):MatchL(s,p);
  public static double Count(int n,int sr,int sc,int tr,int tc){
    var cur=new Tab(4096); var nxt=new Tab(4096); cur.Add(0,1); double ans=0; int peak=0; var clock=System.Diagnostics.Stopwatch.StartNew();
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++){
      bool term=(i==sr&&j==sc)||(i==tr&&j==tc), canD=i<n-1, canR=j<n-1; nxt.Reset((long)(cur.Count*1.15)); if(cur.Count>peak)peak=cur.Count;
      var K=cur.K;var V=cur.V;
      for(int x=0;x<K.Length;x++){ ulong s=K[x]; if(s==ulong.MaxValue)continue; double v=V[x];
        int a=Get(s,j),b=Get(s,j+1); ulong z=Set(Set(s,j,0),j+1,0);
        if(term){
          if(a==0&&b==0){ if(canD)nxt.Add(Set(z,j,3),v); if(canR)nxt.Add(Set(z,j+1,3),v); }
          else if(a!=0&&b!=0){}
          else { int p=a!=0?j:j+1,c=a!=0?a:b;
            if(c==3){ if(z==0)ans+=v; }
            else nxt.Add(Set(z,Partner(s,p,c),3),v); }
        } else if(a==0&&b==0){
          nxt.Add(z,v); if(canD&&canR)nxt.Add(Set(Set(z,j,1),j+1,2),v);
        } else if(a==0||b==0){ int c=a!=0?a:b;
          if(canD)nxt.Add(Set(z,j,c),v); if(canR)nxt.Add(Set(z,j+1,c),v);
        } else if(a==1&&b==2){ /* cycle */ }
        else if(a==2&&b==1){ nxt.Add(z,v); }
        else if(a==1&&b==1){ nxt.Add(Set(z,MatchR(s,j+1),1),v); }
        else if(a==2&&b==2){ nxt.Add(Set(z,MatchL(s,j),2),v); }
        else if(a==3&&b==3){ if(z==0)ans+=v; }
        else if(a==3){ nxt.Add(Set(z,Partner(s,j+1,b),3),v); }
        else { nxt.Add(Set(z,Partner(s,j,a),3),v); }
      }
      (cur,nxt)=(nxt,cur);
    }
    nxt.Reset(cur.Count); var K2=cur.K;var V2=cur.V;
    for(int x=0;x<K2.Length;x++){ ulong s=K2[x]; if(s==ulong.MaxValue)continue; if(Get(s,n)!=0)continue; nxt.Add(s<<2,V2[x]); }
    (cur,nxt)=(nxt,cur);
    if(n>=17) Console.Error.WriteLine($"n={n} t=({tr},{tc}) s=({sr},{sc}) row {i+1}/{n} states={cur.Count:N0} peak={peak:N0} {clock.Elapsed.TotalSeconds:F0}s");
    }
    return ans;
  }
  static void Main(string[] a){
    // args: threads, then lines on stdin "n sr sc tr tc"
    int th=int.Parse(a[0]); var jobs=new List<int[]>(); string l;
    while((l=Console.ReadLine())!=null){ var t=l.Split(' ',StringSplitOptions.RemoveEmptyEntries); if(t.Length==5) jobs.Add(t.Select(int.Parse).ToArray()); }
    jobs=jobs.OrderByDescending(q=>q[0]).ToList(); var lk=new object();
    Parallel.ForEach(Partitioner.Create(jobs,EnumerablePartitionerOptions.NoBuffering),new ParallelOptions{MaxDegreeOfParallelism=th},q=>{
      var sw=System.Diagnostics.Stopwatch.StartNew(); double r=Count(q[0],q[1],q[2],q[3],q[4]);
      lock(lk){Console.WriteLine($"{q[0]} {q[1]} {q[2]} {q[3]} {q[4]} {r.ToString("R",CultureInfo.InvariantCulture)} {sw.Elapsed.TotalSeconds:F1}");Console.Out.Flush();}
    });
  }
}
