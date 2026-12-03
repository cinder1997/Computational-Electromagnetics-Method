function x = lguass(a,b,flag)
%线性方程组求解的高斯列主元消去法，a为系数矩阵，b为常向量
%flag若为1，则显示中间过程，否则不显示，x为解
    [na,m]=size(a);n=length(b);
    if (na~=m) 
        error('系数矩阵必须是方阵');return;
    end
    if (n~=m) 
        error('系数矩阵的列数必须等于常向量的行数');return;
    end
    if (nargin<3)
        flag=0;
    end

    a=[a,b];
    for(k=1:n-1)
        %选主元
        [ap,p]=max(abs(a(k:n,k)));
        p=p+k-1;
        if(p>k)
            t=a(k,:);
            a(k,:)=a(p,:);
            a(p,:)=t;
        end
        %消元
        a((k+1):n,(k+1):(n+1))=a((k+1):n,(k+1):(n+1)) - a((k+1):n,k)/a(k,k)*a(k,(k+1):(n+1));
        a((k+1):n,k)=zeros(n-k,1);
        if(flag==1)
            a
        end
    end
    %回代
    x=zeros(n,1);x(n)=a(n,n+1)/a(n,n);
    for k=n-1:-1:1
        x(k,:)=(a(k,n+1)-a(k,(k+1):n)*x((k+1):n))/a(k,k);
    end


end

