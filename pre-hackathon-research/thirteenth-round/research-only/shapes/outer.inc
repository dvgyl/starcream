    struct Arc {int al,ah,bl,bh,cl,ch,dl,dh;};
    template<bool inner>
    static L segment(const Mass *r,int h,int sigma,int q,int a,int b,L K){
        L v=L(16)*q*b;
        double lo=-1e20,hi=1e20;
        if(a){
            L disc=v*v+L(a)*K;
            if(disc<0)return 0;
            double u=std::sqrt(double(disc));
            lo=(double(v)-u)/a;
            hi=(double(v)+u)/a;
        }else if(v>0)lo=-double(K)/(2*v);
        else if(v<0)hi=-double(K)/(2*v);
        else if(K<0||(inner&&K==0))return 0;
        double delta=inner ? -1.0001:1.0001;
        lo=max(1.,lo-delta);hi=min(double(h),hi+delta);
        if(lo>hi)return 0;
        int i=int(std::ceil(lo)),j=int(std::floor(hi));
        if(j<i)return 0;
        if(sigma<0){int a=-i;i=-j;j=a;}
        return inner ? r[i].b-r[j+1].b : r[j+1].p-r[i].p;
    }
    L arc(const Table &a,Arc d){
        int h=a.h,q=a.q;
        if(a.i1<a.i0)return 0;
        L ans=0;
        rows+=a.i1-a.i0+1;
        int bm=max(-d.bl,d.bh);
        for(int y=a.i0;y<=a.i1;y++){
            auto r=a.row(y)+q*ORIGIN;
            L yy=L(y)*(y>=0?d.ch:d.cl),zz=L(y)*(y>=0?d.cl:d.ch);
            int cm=max(-d.cl,d.ch);
            L kp=32LL*q*(L(q)*d.dh+yy+cm)-L(d.al)*sq(max(0,abs(y)-1));
            L kn=32LL*q*(L(q)*d.dl+zz-cm)-L(d.ah)*sq(abs(y)+1);
            if(kp>=-32LL*q*bm)ans+=r[1].p-r[0].p;
            if(kn>d.ah+32LL*q*bm)ans-=r[1].b-r[0].b;
            ans+=segment<false>(r,h-ORIGIN*q,1,q,d.al,d.bh,kp);
            ans+=segment<false>(r,h+ORIGIN*q,-1,q,d.al,-d.bl,kp);
            ans+=segment<true>(r,h-ORIGIN*q,1,q,d.ah,d.bl,kn);
            ans+=segment<true>(r,h+ORIGIN*q,-1,q,d.ah,-d.bh,kn);
        }
        return ans;
    }
    L outside(Arc d,int k){
        L ans=s[0];
        for(int j=0;j<k;j++)ans+=arc(G.base[j],d);
        ans+=arc(G.all[k],d);
        return ans;
    }
    L obest=0;
    Arc far={};
    void farvisit(Arc d){
        ++calls;
        if(calls%100000==0)status();
        int wa=(d.ah-d.al)*4,wb=(d.bh-d.bl)*8,wc=(d.ch-d.cl)*8,wd=(d.dh-d.dl)*DIV;
        int ww=max(max(wa,wb),max(wc,wd));
        int k=0;
        while(k<G.top && ww<(BASE>>k)*2)k++;
        L ub=outside(d,k);
        if(ub<=max(best,target)||ww<=floor||calls>limit){
            ++leaves;
            if(ub>max(best,target))ub=outside(d,G.top);
            if(ub>obest){obest=ub;far=d;}
            best=max(best,ub);
            return;
        }
        Arc e=d;
        if(wd==ww)e.dl=d.dh=d.dl+wd/(2*DIV);
        else if(wa==ww)e.al=d.ah=d.al+wa/8;
        else if(wb==ww)e.bl=d.bh=d.bl+wb/16;
        else e.cl=d.ch=d.cl+wc/16;
        farvisit(d);farvisit(e);
    }
    void distant(){
        assert(G.top<=8 && floor>=8);
        for(int sign:{-BASE/DIV,BASE/DIV}){
            farvisit({0,BASE,sign,sign,-BASE/DIV,BASE/DIV,-1024*BASE,1024*BASE});
            status();
            farvisit({0,BASE,-BASE/DIV,BASE/DIV,sign,sign,-1024*BASE,1024*BASE});
            status();
        }
        s[51]=obest;
        s[52]=far.al;s[53]=far.ah;s[54]=far.bl;s[55]=far.bh;
        s[56]=far.cl;s[57]=far.ch;s[58]=far.dl;s[59]=far.dh;
    }

